#ifndef FILTER_H
#define FILTER_H

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <deque>
#include <map>
#include <cmath>
#include <cstdlib>
#include <boost/unordered_map.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/program_options/cmdline.hpp>
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/parsers.hpp>
#include <boost/program_options/variables_map.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/date_time/gregorian/gregorian.hpp>
#include <boost/iostreams/stream.hpp>
#include <boost/iostreams/stream_buffer.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/zlib.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/icl/interval_map.hpp>
#include <boost/filesystem.hpp>
#include <boost/tokenizer.hpp>

#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <htslib/tbx.h>


#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>
#include <stdio.h>

#include "tags.h"
#include "version.h"
#include "util.h"
#include "modvcf.h"
#include "popgen.h"

namespace torali
{
  
  
  struct FilterConfig {
    bool filterForPass;
    bool hasSampleFile;
    bool softFilter;
    std::string sexArg;
    bool noRefine;
    bool noCollapse;
    bool longread;
    int32_t minsize;
    int32_t maxsize;
    int32_t coverage;
    int32_t qualthres;
    int32_t rdist;
    int32_t rdMinSize;
    int32_t rminshared;
    uint32_t maxiter;
    double epsilon;
    float ratiogeno;
    float altaf;
    float controlcont;
    float pmiss;
    int32_t alleleDiff;
    float genogq;
    float genogqMulti;
    int32_t multiAltReads;
    float multiAltFrac;
    float hwe;
    float rsize;
    float rcorr;
    float rddel;
    float rddup;
    float maxsd;
    float cnvmap;
    float cnvmaxmiss;
    float cnvmaxaf;
    float recCnv;
    float pgerm;
    float cn_offset;
    std::string filter;
    std::set<std::string> tumorSet;
    std::set<std::string> controlSet;
    boost::filesystem::path outfile;
    boost::filesystem::path samplefile;
    boost::filesystem::path vcffile;
  };
  
  
  // redundant SV buffer
  struct RedRec {
    bcf1_t* rec;
    std::vector<int8_t> dos;
    std::string svtype;
    int32_t spos;
    int32_t epos;
    int32_t len;
    int32_t ac;
    int32_t ncalled;
    float qual;
    float rsq = -1;
    int32_t alleleid = -1;
    bool precise;
    bool eligible;
    bool redundant;
  };

  // Redundant record sort
  inline bool
  _redBetter(RedRec const& a, RedRec const& b) {
    if ((a.rsq >= 0) && (b.rsq >= 0) && (std::abs(a.rsq - b.rsq) > 0.05)) return (a.rsq > b.rsq);
    if (a.precise != b.precise) return a.precise;
    if (a.ncalled != b.ncalled) return (a.ncalled > b.ncalled);
    if (a.ac != b.ac) return (a.ac > b.ac);
    return (a.qual > b.qual);
  }

  // Proximity of two SV sites
  inline bool
  _redProximal(RedRec const& a, RedRec const& b, int32_t const rdist, float const rsize) {
    if (a.svtype != b.svtype) return false;
    if ((a.alleleid >= 0) && (a.alleleid == b.alleleid)) return false;
    if (a.svtype == "BND") return false; // ignore BND
    if (std::abs(a.spos - b.spos) > rdist) return false;
    if (a.svtype != "INS") {
      if (std::abs(a.epos - b.epos) > rdist) return false;
    }
    int32_t mn = std::min(a.len, b.len);
    int32_t mx = std::max(a.len, b.len);
    if ((mx > 0) && ((float) mn / (float) mx < rsize)) return false;
    return true;
  }

  // Containment-overlap for CNVs
  inline bool
  _redReciprocal(RedRec const& a, RedRec const& b, float const recOverlap) {
    int32_t ovlStart = std::max(a.spos, b.spos);
    int32_t ovlEnd = std::min(a.epos, b.epos);
    int32_t ovl = ovlEnd - ovlStart;
    if (ovl <= 0) return false;
    int32_t mn = std::min(a.epos - a.spos, b.epos - b.spos);
    if (mn <= 0) return false;
    return ((float) ovl / (float) mn >= recOverlap);
  }

  // Read-depth noise of a CNV site
  inline double
  _detruncatedSd(double const sdTrunc) {
    auto truncSd = [](double const sigma) {
      double const a = 0.5 / sigma;
      double const Z = std::erf(a / std::sqrt(2.0));
      double const phi = std::exp(-0.5 * a * a) / std::sqrt(2.0 * std::acos(-1.0));
      return sigma * std::sqrt(std::max(1e-12, 1.0 - 2.0 * a * phi / Z));
    };
    double lo = 0.01;
    double hi = 2.0;
    if (sdTrunc <= truncSd(lo)) return lo;
    if (sdTrunc >= truncSd(hi)) return hi;
    for(uint32_t iter = 0; iter < 40; ++iter) {
      double const mid = 0.5 * (lo + hi);
      if (truncSd(mid) < sdTrunc) lo = mid;
      else hi = mid;
    }
    return 0.5 * (lo + hi);
  }

  inline double
  _noiseTail(double const sdTrunc) {
    double const sigma = _detruncatedSd(sdTrunc);
    return 0.5 * 0.5 * std::erfc((0.5 / sigma) / std::sqrt(2.0));
  }

  // remove redundant SVs
  inline void
  _flushRedundancy(std::vector<RedRec>& win, int32_t const flushBelow, bool const flushAll, htsFile* ofile, bcf_hdr_t* hdr_out, bool const softFilter, int32_t const redId) {
    std::vector<RedRec> keep;
    keep.reserve(win.size());
    for(std::vector<RedRec>::iterator it = win.begin(); it != win.end(); ++it) {
      if ((!flushAll) && (it->spos >= flushBelow)) {
	keep.push_back(*it);
	continue;
      }
      bool drop = false;
      if ((it->eligible) && (it->redundant)) {
	if (softFilter) bcf_update_filter(hdr_out, it->rec, const_cast<int32_t*>(&redId), 1);
	else drop = true;
      }
      if (!drop) bcf_write1(ofile, hdr_out, it->rec);
      bcf_destroy(it->rec);
    }
    win.swap(keep);
  }

  // Multi-allelic locus
  struct LocusRecord {
    bcf1_t* rec;
    int32_t alleleid;
    int32_t midx;
  };

  struct LocusGroup {
    int32_t nallele;
    int32_t seen;
    int32_t served;
    int32_t firstPos;
    bool computed;
    std::vector<int32_t> controlLen;
    std::vector<LocusAllele> member;

    LocusGroup() : nallele(0), seen(0), served(0), firstPos(-1), computed(false) {}
  };

  // Control carriers?
  template<typename TConfig>
  inline bool
  _controlCarrier(TConfig const& c, bcf_hdr_t* hdr, bcf1_t* rec) {
    bcf_unpack(rec, BCF_UN_ALL);
    int32_t* gt = NULL;
    int ngt = 0;
    int32_t nsmpl = bcf_hdr_nsamples(hdr);
    bool carrier = false;
    if (bcf_get_genotypes(hdr, rec, &gt, &ngt) > 0) {
      int32_t stride = ngt / nsmpl;
      for(int32_t i = 0; ((i < nsmpl) && (!carrier)); ++i) {
	if (c.controlSet.find(hdr->samples[i]) == c.controlSet.end()) continue;
	for(int32_t k = 0; k < stride; ++k) {
	  int32_t g = gt[i * stride + k];
	  if ((g == bcf_int32_vector_end) || (bcf_gt_is_missing(g))) continue;
	  if (bcf_gt_allele(g) > 0) carrier = true;
	}
      }
    }
    if (gt != NULL) free(gt);
    return carrier;
  }

  // GLs of an allele
  template<typename TConfig>
  inline bool
  _locusAllele(TConfig const& c, bcf_hdr_t* hdr, bcf1_t* rec, SexModel const& sm, LocusAllele& la) {
    if ((rec->qual < c.qualthres) || (rec->n_allele != 2)) return false;
    if ((c.filterForPass) && (bcf_has_filter(hdr, rec, const_cast<char*>("PASS")) != 1)) return false;
    int32_t nsvt = 0;
    char* svt = NULL;
    bcf_get_info_string(hdr, rec, "SVTYPE", &svt, &nsvt);
    bool indel = ((svt != NULL) && ((std::string(svt) == "DEL") || (std::string(svt) == "INS")));
    if (svt != NULL) free(svt);
    if (!indel) return false;
    int32_t nsvend = 0;
    int32_t* svend = NULL;
    bcf_get_info_int32(hdr, rec, "END", &svend, &nsvend);
    int32_t pos2Val = (svend != NULL) ? (*svend) : rec->pos;
    if (svend != NULL) free(svend);
    bcf_unpack(rec, BCF_UN_ALL);
    int32_t nsmpl = bcf_hdr_nsamples(hdr);
    int ngt = 0;
    int32_t* gt = NULL;
    int npl = 0;
    int32_t* pl = NULL;
    int32_t ngtVal = bcf_get_format_int32(hdr, rec, "GT", &gt, &ngt);
    int32_t nplVal = bcf_get_format_int32(hdr, rec, "PL", &pl, &npl);
    int32_t gtStride = (ngtVal > 0) ? (ngtVal / nsmpl) : 0;
    int32_t plStride = (nplVal > 0) ? (nplVal / nsmpl) : 0;
    bool valid = ((gtStride > 0) && (plStride >= 2));
    if (valid) {
      la.pl.assign(3 * nsmpl, -1);
      la.dos.assign(nsmpl, -1);
      la.ploidy.assign(nsmpl, 2);
      for (int i = 0; i < nsmpl; ++i) {
	if (!sm.sex.empty()) la.ploidy[i] = _svPloidy(sm, sm.sex[i], rec->rid, rec->pos, rec->rid, pos2Val);
	if ((gtStride == 1) || (gt[i*gtStride + 1] == bcf_int32_vector_end)) {
	  if (la.ploidy[i] == 2) la.ploidy[i] = 1;
	}
	if (la.ploidy[i] == 0) continue;
	int32_t* plp = pl + i * plStride;
	if ((plp[0] == bcf_int32_missing) || (plp[0] == bcf_int32_vector_end)) continue;
	bool hapEncoded = ((plStride == 2) || (plp[2] == bcf_int32_vector_end) || (plp[2] == bcf_int32_missing));
	if (la.ploidy[i] == 1) {
	  int32_t plRef = plp[0];
	  int32_t plAlt = (hapEncoded) ? plp[1] : plp[2];
	  if ((plAlt == bcf_int32_missing) || (plAlt == bcf_int32_vector_end)) continue;
	  int32_t g0 = gt[i*gtStride];
	  if (!hapEncoded) g0 = bcf_gt_unphased((plAlt < plRef) ? 1 : 0);
	  if (bcf_gt_is_missing(g0)) continue;
	  la.pl[3 * i] = plRef;
	  la.pl[3 * i + 2] = plAlt;
	  la.dos[i] = (bcf_gt_allele(g0) > 0) ? 1 : 0;
	} else {
	  if ((hapEncoded) || (plStride < 3)) continue;
	  if ((plp[1] == bcf_int32_missing) || (plp[1] == bcf_int32_vector_end)) continue;
	  int32_t a0 = bcf_gt_allele(gt[i*gtStride]);
	  int32_t a1 = bcf_gt_allele(gt[i*gtStride + 1]);
	  if ((a0 < 0) || (a0 > 1) || (a1 < 0) || (a1 > 1)) continue;
	  for(int k = 0; k < 3; ++k) la.pl[3 * i + k] = plp[k];
	  la.dos[i] = a0 + a1;
	}
      }
    }
    if (gt != NULL) free(gt);
    if (pl != NULL) free(pl);
    return valid;
  }

  // CNV record idx
  struct CnvIdxRec {
    int32_t start;
    int32_t end;
    std::vector<float> rdcn;
    std::vector<float> rdsd;
  };

  typedef std::map<int32_t, std::vector<CnvIdxRec> > TCnvIndex;

  template<typename TConfig>
  inline void
  _indexCNV(TConfig const& c, TCnvIndex& cnvIdx) {
    htsFile* ifile = bcf_open(c.vcffile.string().c_str(), "r");
    if (ifile == NULL) return;
    bcf_hdr_t* hdr = bcf_hdr_read(ifile);
    if (hdr == NULL) {
      bcf_close(ifile);
      return;
    }
    int32_t const nsmpl = bcf_hdr_nsamples(hdr);
    bcf1_t* rec = bcf_init();
    int32_t nsvt = 0;
    char* svt = NULL;
    int32_t nsvend = 0;
    int32_t* svend = NULL;
    int32_t nrdcn = 0;
    float* rdcn = NULL;
    int32_t nrdsd = 0;
    float* rdsd = NULL;
    while (bcf_read(ifile, hdr, rec) == 0) {
      bcf_unpack(rec, BCF_UN_ALL);
      if (bcf_get_info_string(hdr, rec, "SVTYPE", &svt, &nsvt) <= 0) continue;
      if (std::string(svt) != "CNV") continue;
      if (bcf_get_info_int32(hdr, rec, "END", &svend, &nsvend) <= 0) continue;
      if ((bcf_get_format_float(hdr, rec, "RDCN", &rdcn, &nrdcn) < nsmpl) || (bcf_get_format_float(hdr, rec, "RDSD", &rdsd, &nrdsd) < nsmpl)) continue;
      CnvIdxRec cr;
      cr.start = rec->pos;
      cr.end = *svend;
      bool valid = true;
      for(int32_t i = 0; i < nsmpl; ++i) {
	if ((!std::isfinite(rdcn[i])) || (rdcn[i] < 0)) valid = false;
	cr.rdcn.push_back(rdcn[i]);
	cr.rdsd.push_back(rdsd[i]);
      }
      if (valid) cnvIdx[rec->rid].push_back(cr);
    }
    free(svt);
    free(svend);
    free(rdcn);
    free(rdsd);
    bcf_destroy(rec);
    bcf_hdr_destroy(hdr);
    bcf_close(ifile);
  }

  // Smallest CNV record enclosing [start, end)
  inline CnvIdxRec const*
  _enclosingCNV(TCnvIndex const& cnvIdx, int32_t const rid, int32_t const start, int32_t const end) {
    TCnvIndex::const_iterator it = cnvIdx.find(rid);
    if (it == cnvIdx.end()) return NULL;
    CnvIdxRec const* best = NULL;
    for(uint32_t i = 0; i < it->second.size(); ++i) {
      CnvIdxRec const& cr = it->second[i];
      if ((cr.start > start) || (cr.end < end) || (cr.end - cr.start <= end - start)) continue;
      if ((best == NULL) || (cr.end - cr.start < best->end - best->start)) best = &cr;
    }
    return best;
  }

  // Somatic CNV filter
  template<typename TConfig>
  inline bool
  _filterSomaticCNV(TConfig const& c, bcf_hdr_t* hdr, bcf_hdr_t* hdr_out, bcf1_t* rec, TCnvIndex const& cnvIdx) {
    // nested CNV
    CnvIdxRec const* encl = NULL;
    {
      int32_t nsvend = 0;
      int32_t* svend = NULL;
      if (bcf_get_info_int32(hdr, rec, "END", &svend, &nsvend) > 0) encl = _enclosingCNV(cnvIdx, rec->rid, rec->pos, *svend);
      free(svend);
    }
    int32_t nsmpl = bcf_hdr_nsamples(hdr);
    int32_t nrdcn = 0;
    int32_t nrdsd = 0;
    float* rdcn = NULL;
    float* rdsd = NULL;
    bcf_get_format_float(hdr, rec, "RDCN", &rdcn, &nrdcn);
    bcf_get_format_float(hdr, rec, "RDSD", &rdsd, &nrdsd);
    // Allele-specific CN
    int32_t ncnmaj = 0;
    int32_t ncnmin = 0;
    int32_t* cnmaj = NULL;
    int32_t* cnmin = NULL;
    bcf_get_format_int32(hdr, rec, "CNMAJ", &cnmaj, &ncnmaj);
    bcf_get_format_int32(hdr, rec, "CNMIN", &cnmin, &ncnmin);
    bool const hasAllele = ((cnmaj != NULL) && (cnmin != NULL) && (ncnmaj >= nsmpl) && (ncnmin >= nsmpl));
    int32_t nbaf = 0;
    float* baf = NULL;
    bcf_get_format_float(hdr, rec, "BAF", &baf, &nbaf);
    bool const hasBaf = ((baf != NULL) && (nbaf >= nsmpl));
    double const minBafDiff = 0.05;
    bool fail = true;
    if ((rdcn != NULL) && (rdsd != NULL) && (nrdcn >= nsmpl) && (nrdsd >= nsmpl)) {
      typedef std::pair<float, float> TCnSd;
      typedef std::pair<int32_t, int32_t> TAllele;
      std::vector<TCnSd> control;
      std::vector<TCnSd> tumor;
      std::vector<TAllele> controlAl;
      std::vector<TAllele> tumorAl;
      std::vector<float> controlBaf;
      std::vector<float> tumorBaf;
      std::vector<int32_t> controlIdx;
      std::vector<int32_t> tumorIdx;
      bool invalidCNV = false;
      for (int32_t i = 0; i < nsmpl; ++i) {
	if ((!std::isfinite(rdcn[i])) || (rdcn[i] == -1)) { invalidCNV = true; break; }
	TAllele al(-1, -1);
	if ((hasAllele) && (cnmaj[i] != bcf_int32_missing) && (cnmin[i] != bcf_int32_missing) && (cnmaj[i] >= 0)) al = std::make_pair(cnmaj[i], cnmin[i]);
	float bf = -1;
	if ((hasBaf) && (!bcf_float_is_missing(baf[i])) && (std::isfinite(baf[i])) && (baf[i] >= 0)) bf = baf[i];
	if (c.controlSet.find(hdr->samples[i]) != c.controlSet.end()) {
	  control.push_back(std::make_pair(rdcn[i], rdsd[i]));
	  controlAl.push_back(al);
	  controlBaf.push_back(bf);
	  controlIdx.push_back(i);
	} else if (c.tumorSet.find(hdr->samples[i]) != c.tumorSet.end()) {
	  tumor.push_back(std::make_pair(rdcn[i], rdsd[i]));
	  tumorAl.push_back(al);
	  tumorBaf.push_back(bf);
	  tumorIdx.push_back(i);
	}
      }
      if ((!invalidCNV) && (!tumor.empty()) && (!control.empty())) {
	double bestCnOffset = 0;
	bool somaticcnv = false;
	bool somaticLoh = false;
	double lowestp = 1;
	for (uint32_t i = 0; i < tumor.size(); ++i) {
	  bool germcnv = false;
	  double highestprob = 0;
	  double tcnoffset = -1;
	  // Change of the allelic state
	  bool alleleDiff = ((tumorAl[i].first >= 0) && (tumorBaf[i] >= 0));
	  uint32_t nAnnotated = 0;
	  for (uint32_t k = 0; k < control.size(); ++k) {
	    if (controlAl[k].first < 0) continue;
	    ++nAnnotated;
	    if (controlAl[k].first + controlAl[k].second != 2) alleleDiff = false;
	    if ((controlAl[k].first == tumorAl[i].first) && (controlAl[k].second == tumorAl[i].second)) alleleDiff = false;
	    else if ((controlBaf[k] < 0) || (std::abs(tumorBaf[i] - controlBaf[k]) < minBafDiff)) alleleDiff = false;
	  }
	  if (nAnnotated == 0) alleleDiff = false;
	  for (uint32_t k = 0; k < control.size(); ++k) {
	    double const seT = std::max(0.025, (double) tumor[i].second / std::sqrt(10.0));
	    double const seC = std::max(0.025, (double) control[k].second / std::sqrt(10.0));
	    double tval = tumor[i].first;
	    double cval = control[k].first;
	    double var = seT * seT + seC * seC;
	    if (encl != NULL) {
	      // Nested
	      cval = std::max(0.0, (double) encl->rdcn[tumorIdx[i]] + ((double) control[k].first - (double) encl->rdcn[controlIdx[k]]));
	      double const seTe = std::max(0.025, (double) encl->rdsd[tumorIdx[i]] / std::sqrt(10.0));
	      double const seCe = std::max(0.025, (double) encl->rdsd[controlIdx[k]] / std::sqrt(10.0));
	      var += seTe * seTe + seCe * seCe;
	    }
	    double const z = std::abs(tval - cval) / std::sqrt(var);
	    boost::math::normal sn(0.0, 1.0);
	    double prob = 2.0 * boost::math::cdf(boost::math::complement(sn, z));
	    if (prob > c.pgerm) germcnv = true;
	    else if (prob > highestprob) highestprob = prob;
	    double cndiff = std::abs(tval - cval);
	    if (cndiff < c.cn_offset) germcnv = true;
	    else if ((tcnoffset == -1) || (cndiff < tcnoffset)) tcnoffset = cndiff;
	  }
	  if (!germcnv) {
	    somaticcnv = true;
	    if ((highestprob < lowestp) && (tcnoffset > bestCnOffset)) { lowestp = highestprob; bestCnOffset = tcnoffset; }
	  } else if (alleleDiff) {
	    somaticcnv = true;
	    somaticLoh = true;
	  }
	}
	if (somaticcnv) {
	  if (somaticLoh) {
	    _remove_info_tag(hdr_out, rec, "ALLELIC");
	    bcf_update_info_flag(hdr_out, rec, "ALLELIC", NULL, 1);
	  }
	  fail = false;
	  _remove_info_tag(hdr_out, rec, "SOMATIC");
	  bcf_update_info_flag(hdr_out, rec, "SOMATIC", NULL, 1);
	  float pg = (float) lowestp;
	  _remove_info_tag(hdr_out, rec, "PGERM");
	  bcf_update_info_float(hdr_out, rec, "PGERM", &pg, 1);
	  float cndiv = (float) bestCnOffset;
	  _remove_info_tag(hdr_out, rec, "CNDIFF");
	  bcf_update_info_float(hdr_out, rec, "CNDIFF", &cndiv, 1);
	}
      }
    }
    if (rdcn != NULL) free(rdcn);
    if (rdsd != NULL) free(rdsd);
    if (cnmaj != NULL) free(cnmaj);
    if (cnmin != NULL) free(cnmin);
    if (baf != NULL) free(baf);
    return fail;
  }

  // Germline CNV filter
  template<typename TConfig>
  inline bool
  _filterGermlineCNV(TConfig const& c, bcf_hdr_t* hdr, bcf_hdr_t* hdr_out, bcf1_t* rec, SexModel const& sm, std::vector<int8_t>& dos, int32_t& cnvac, int32_t& cnvncalled, std::string& outSvtype) {
    int32_t nsmpl = bcf_hdr_nsamples(hdr);
    outSvtype = "CNV";

    // Fetch copy-number state fields
    int32_t ncnval = 0;
    int32_t* cnval = NULL;
    int32_t nrdcn = 0;
    float* rdcn = NULL;
    int32_t ngqval = 0;
    int32_t* gqval = NULL;
    int32_t ncnl = 0;
    float* cnl = NULL;
    bcf_get_format_int32(hdr, rec, "CN", &cnval, &ncnval);
    bcf_get_format_float(hdr, rec, "RDCN", &rdcn, &nrdcn);
    bcf_get_format_int32(hdr, rec, "GQ", &gqval, &ngqval);
    bcf_get_format_float(hdr, rec, "CNL", &cnl, &ncnl);
    // CNV span mappability and uniqueness
    float mpfrac = 1;
    float uqfrac = 1;
    float* mpval = NULL; int32_t nmp = 0;
    float* uqval = NULL; int32_t nuq = 0;
    if (bcf_get_info_float(hdr, rec, "MP", &mpval, &nmp) > 0) mpfrac = mpval[0];
    if (bcf_get_info_float(hdr, rec, "UNIQ", &uqval, &nuq) > 0) uqfrac = uqval[0];
    if (mpval != NULL) free(mpval);
    if (uqval != NULL) free(uqval);
    // Discovery
    int32_t suppLoss = -1;
    int32_t suppGain = -1;
    int32_t* suppval = NULL; int32_t nsupp = 0;
    if (bcf_get_info_int32(hdr, rec, "SUPPLOSS", &suppval, &nsupp) > 0) suppLoss = suppval[0];
    if (bcf_get_info_int32(hdr, rec, "SUPPGAIN", &suppval, &nsupp) > 0) suppGain = suppval[0];
    if (suppval != NULL) free(suppval);
    bool ok = ((rdcn != NULL) && (nrdcn >= nsmpl));
    if (ok && (ncnval < nsmpl)) cnval = (int32_t*) realloc(cnval, nsmpl * sizeof(int32_t));
    if (ok && (ngqval < nsmpl)) gqval = (int32_t*) realloc(gqval, nsmpl * sizeof(int32_t));
    if (ok && (ncnl < nsmpl * MAX_CN)) {
      cnl = (float*) realloc(cnl, nsmpl * MAX_CN * sizeof(float));
      for (int32_t k = 0; k < nsmpl * MAX_CN; ++k) bcf_float_set_missing(cnl[k]);
    }
    int32_t* gts = (int32_t*) malloc(nsmpl * 2 * sizeof(int32_t));
    int32_t* plval = (int32_t*) malloc(nsmpl * 3 * sizeof(int32_t));
    std::vector<bool> validSmpl(nsmpl, false);
    std::vector<bool> confident(nsmpl, false);
    dos.assign(nsmpl, (int8_t) -1);
    std::vector<int32_t> off(nsmpl, 0);
    int32_t nploidy = nsmpl;
    if (!sm.sex.empty()) {
      int32_t cnvEnd = rec->pos;
      int32_t* endval = NULL; int32_t nend = 0;
      if (bcf_get_info_int32(hdr, rec, "END", &endval, &nend) > 0) cnvEnd = endval[0];
      if (endval != NULL) free(endval);
      int32_t const cnvMid = (int32_t) (((int64_t) rec->pos + (int64_t) cnvEnd) / 2);
      for (int32_t i = 0; i < nsmpl; ++i) {
	off[i] = 2 - (int32_t) _ploidy(sm, sm.sex[i], rec->rid, cnvMid);
	if (off[i] == 2) --nploidy;
      }
    }
    cnvac = 0;
    cnvncalled = 0;

    bool refined = false;
    bool hapOnly = false;
    bool keep = false;
    int32_t ncar = 0;
    double ficStore = 0;
    double hwepvalStore = 1;
    double cnsdStore = 0;
    double afStore = -1;

    double cnshift = 0;
    double sd = 0.025;
    if (ok) {
      // CN normalization
      std::vector<double> shiftv;
      for (int32_t i = 0; i < nsmpl; ++i) {
	if ((std::isfinite(rdcn[i])) && (rdcn[i] != -1) && (off[i] < 2)) {
	  validSmpl[i] = true;
	  shiftv.push_back((boost::math::round(rdcn[i]) - rdcn[i]) * (double) (off[i] + 1));   // per two copies
	}
      }
      if (!shiftv.empty()) {
	std::sort(shiftv.begin(), shiftv.end());
	cnshift = shiftv[shiftv.size() / 2];
      }
      for (int32_t i = 0; i < nsmpl; ++i) if (validSmpl[i]) rdcn[i] += cnshift / (double) (off[i] + 1);

      // Main CN
      std::vector<int32_t> cncount(MAX_CN, 0);
      for (int32_t i = 0; i < nsmpl; ++i) {
	if (!validSmpl[i]) continue;
	int32_t r = boost::math::iround(rdcn[i]) + off[i];
	if ((r >= 0) && (r < MAX_CN)) ++cncount[r];
      }
      int32_t cnmain = 0;
      for (uint32_t k = 1; k < MAX_CN; ++k) {
	if (cncount[k] > cncount[cnmain]) cnmain = k;
      }

      // Population SD around main CN
      double sMean = 0;
      int32_t nMain = 0;
      for (int32_t i = 0; i < nsmpl; ++i) {
	if ((validSmpl[i]) && (boost::math::iround(rdcn[i]) + off[i] == cnmain)) {
	  sMean += rdcn[i] + off[i];
	  ++nMain;
	}
      }
      if (nMain > 0) sMean /= (double) nMain;
      double sVar = 0;
      for (int32_t i = 0; i < nsmpl; ++i) {
	if ((validSmpl[i]) && (boost::math::iround(rdcn[i]) + off[i] == cnmain)) sVar += (rdcn[i] + off[i] - sMean) * (rdcn[i] + off[i] - sMean);
      }
      sd = (nMain > 0) ? std::sqrt(sVar / (double) nMain) : 0.025;
      if (sd < 0.025) sd = 0.025;
      cnsdStore = sd;
      // CNL
      double const sdFit = _detruncatedSd(sd);

      // GQ estimate
      int32_t nconf = 0;
      for (int32_t i = 0; i < nsmpl; ++i) {
	if (!validSmpl[i]) {
	  gqval[i] = 0;
	  continue;
	}
	_computeCNLs(c, rdcn[i], sdFit, cnl, gqval, i, 2);
	if (gqval[i] >= c.genogq) {
	  confident[i] = true;
	  ++nconf;
	}
      }

      // DEL or DUP
      int32_t hdel = 0;
      int32_t hdup = 0;
      int32_t hbeyond = 0;
      for (int32_t i = 0; i < nsmpl; ++i) {
	if (!confident[i]) continue;
	int32_t r = boost::math::iround(rdcn[i]) + off[i];
	if ((r == 0) || (r == 1)) ++hdel;
	else if ((r == 3) || (r == 4)) ++hdup;
	else if (r >= 5) ++hbeyond;
      }
      ncar = hdel + hdup + hbeyond;
      // Noise floor
      double const q = _noiseTail(sd);
      double const nref = (double) std::max(0, nconf - ncar);
      double const floorNoise = q * nref + 3.0 * std::sqrt(q * nref * (1.0 - q));
      // Discovery
      bool const dirKnown = ((suppLoss >= 0) && (suppGain >= 0) && (suppLoss + suppGain > 0));
      bool const dirLoss = ((dirKnown) && ((double) suppGain <= 0.05 * (double) (suppLoss + suppGain)));
      bool const dirGain = ((dirKnown) && ((double) suppLoss <= 0.05 * (double) (suppLoss + suppGain)));
      bool const multiCopy = ((double) hbeyond > 0.05 * (double) ncar);
      std::string cls = "CNV";
      if ((nconf < 50) || (ncar == 0)) cls = "DROP";
      else if (dirLoss) cls = ((double) hdel > floorNoise) ? ((multiCopy) ? "CNV" : "DEL") : "DROP";
      else if (dirGain) cls = ((double) (hdup + hbeyond) > floorNoise) ? ((multiCopy) ? "CNV" : "DUP") : "DROP";
      else if ((double) std::max(hdel, hdup + hbeyond) <= floorNoise) cls = "DROP";
      else if ((hdel >= hdup) && ((double) (hdup + hbeyond) <= 0.05 * (double) ncar)) cls = "DEL";
      else if ((hdup > hdel) && ((double) (hdel + hbeyond) <= 0.05 * (double) ncar)) cls = "DUP";

      if (cls != "DROP") {
	keep = true;
	outSvtype = cls;
	bool biallelic = ((cls == "DEL") || (cls == "DUP"));
	int32_t sRR = 2;
	int32_t sRA = 1;
	int32_t sAA = 0;
	if (cls == "DUP") {
	  sRA = 3;
	  sAA = 4;
	}

	// Recompute CNL
	typedef std::vector<double> TGLs;
	std::vector<TGLs> glVector;
	std::vector<TGLs> glPairs;
	for (int32_t i = 0; i < nsmpl; ++i) {
	  if (!validSmpl[i]) {
	    gts[i*2] = bcf_gt_missing; gts[i*2 + 1] = bcf_gt_missing;
	    for (int32_t k = 0; k < 3; ++k) plval[i*3 + k] = bcf_int32_missing;
	    cnval[i] = bcf_int32_missing;
	    gqval[i] = 0;
	    continue;
	  }
	  _computeCNLs(c, rdcn[i], sdFit, cnl, gqval, i, 2);
	  cnval[i] = boost::math::iround(rdcn[i]);
	  if (!biallelic) {
	    // multi-allelic CNV
	    gts[i*2] = bcf_gt_missing; gts[i*2 + 1] = bcf_gt_missing;
	    for (int32_t k = 0; k < 3; ++k) plval[i*3 + k] = bcf_int32_missing;
	    if (confident[i]) {
	      dos[i] = (int8_t) std::min(cnval[i] + off[i], 127);
	      ++cnvncalled;
	      if (cnval[i] + off[i] != cnmain) ++cnvac;
	    }
	    continue;
	  }
	  if (cnval[i] + off[i] >= 5) {
	    gts[i*2] = bcf_gt_missing; gts[i*2 + 1] = bcf_gt_missing;
	    for (int32_t k = 0; k < 3; ++k) plval[i*3 + k] = bcf_int32_missing;
	    continue;
	  }
	  if (off[i] == 1) {
	    // Haploid
	    double const hRR = cnl[i*MAX_CN + sRR - 1];
	    double hRA = cnl[i*MAX_CN + sRA - 1];
	    if (cls == "DUP") hRA = std::max(hRA, (double) cnl[i*MAX_CN + sAA - 1]);
	    int32_t const hGt = (hRA > hRR) ? 1 : 0;
	    double const hbest = std::max(hRR, hRA);
	    plval[i*3 + 0] = (int32_t) std::max(0.0, boost::math::round(-10.0 * (hRR - hbest)));
	    plval[i*3 + 1] = (int32_t) std::max(0.0, boost::math::round(-10.0 * (hRA - hbest)));
	    plval[i*3 + 2] = bcf_int32_vector_end;
	    gts[i*2] = bcf_gt_unphased(hGt);
	    gts[i*2 + 1] = bcf_int32_vector_end;
	    if (confident[i]) {
	      TGLs pair(2);
	      pair[0] = std::pow((double) 10.0, hRR);
	      pair[1] = std::pow((double) 10.0, hRA);
	      glPairs.push_back(pair);
	      dos[i] = (int8_t) hGt;
	      cnvac += hGt;
	      ++cnvncalled;
	    }
	    continue;
	  }
	  double glRR = cnl[i*MAX_CN + sRR];
	  double glRA = cnl[i*MAX_CN + sRA];
	  double glAA = cnl[i*MAX_CN + sAA];
	  int32_t bestGt = 0;
	  double glbest = glRR;
	  if (glRA > glbest) {
	    bestGt = 1;
	    glbest = glRA;
	  }
	  if (glAA > glbest) {
	    bestGt = 2;
	    glbest = glAA;
	  }
	  plval[i*3 + 0] = (int32_t) std::max(0.0, boost::math::round(-10.0 * (glRR - glbest)));
	  plval[i*3 + 1] = (int32_t) std::max(0.0, boost::math::round(-10.0 * (glRA - glbest)));
	  plval[i*3 + 2] = (int32_t) std::max(0.0, boost::math::round(-10.0 * (glAA - glbest)));
	  if (bestGt == 0) {
	    gts[i*2] = bcf_gt_unphased(0);
	    gts[i*2 + 1] = bcf_gt_unphased(0);
	  }
	  else if (bestGt == 1) {
	    gts[i*2] = bcf_gt_unphased(0);
	    gts[i*2 + 1] = bcf_gt_unphased(1);
	  }
	  else {
	    gts[i*2] = bcf_gt_unphased(1);
	    gts[i*2 + 1] = bcf_gt_unphased(1);
	  }
	  if (confident[i]) {
	    TGLs tri(3);
	    tri[0] = std::pow((double) 10.0, glRR);
	    tri[1] = std::pow((double) 10.0, glRA);
	    tri[2] = std::pow((double) 10.0, glAA);
	    glVector.push_back(tri);
	    dos[i] = (int8_t) bestGt;
	    cnvac += bestGt;
	    ++cnvncalled;
	  }
	}

	// Population estimates
	if ((!glVector.empty()) || (!glPairs.empty())) {
	  refined = true;
	  hapOnly = glVector.empty();
	  double hweAF[2];
	  hweAF[0] = 0.5;
	  hweAF[1] = 0.5;
	  _estBiallelicAF(c, glVector, glPairs, hweAF);
	  double mleGTFreq[3];
	  mleGTFreq[0] = 0;
	  mleGTFreq[1] = 0;
	  mleGTFreq[2] = 0;
	  double Fic = 0;
	  double rsq = 0;
	  double pval = 1;
	  if (!glVector.empty()) {
	    // GT frequency statistics on the diploid samples
	    double dipAF[2];
	    dipAF[0] = hweAF[0];
	    dipAF[1] = hweAF[1];
	    if (!glPairs.empty()) _estBiallelicAF(c, glVector, dipAF);
	    _estBiallelicGTFreq(c, glVector, mleGTFreq);
	    _estBiallelicFIC(glVector, dipAF, Fic);
	    _estBiallelicHWE_LRT(glVector, dipAF, mleGTFreq, pval);
	  }
	  _estBiallelicRSQ(glVector, glPairs, hweAF, rsq);
	  ficStore = Fic;
	  hwepvalStore = pval;
	  afStore = hweAF[1];
	  float afmle = (float) hweAF[1];
	  int32_t acmle = (int32_t) boost::math::iround(hweAF[1] * (2.0 * (double) glVector.size() + (double) glPairs.size()));
	  float gfmle[3];
	  gfmle[0] = (float) mleGTFreq[0];
	  gfmle[1] = (float) mleGTFreq[1];
	  gfmle[2] = (float) mleGTFreq[2];
	  float ficv = (float) Fic;
	  float rsqv = (float) rsq;
	  float hwev = (float) pval;
	  _remove_info_tag(hdr_out, rec, "AFmle");
	  bcf_update_info_float(hdr_out, rec, "AFmle", &afmle, 1);
	  _remove_info_tag(hdr_out, rec, "ACmle");
	  bcf_update_info_int32(hdr_out, rec, "ACmle", &acmle, 1);
	  _remove_info_tag(hdr_out, rec, "GFmle");
	  bcf_update_info_float(hdr_out, rec, "GFmle", gfmle, 3);
	  _remove_info_tag(hdr_out, rec, "FIC");
	  bcf_update_info_float(hdr_out, rec, "FIC", &ficv, 1);
	  _remove_info_tag(hdr_out, rec, "RSQ");
	  bcf_update_info_float(hdr_out, rec, "RSQ", &rsqv, 1);
	  _remove_info_tag(hdr_out, rec, "HWEpval");
	  bcf_update_info_float(hdr_out, rec, "HWEpval", &hwev, 1);
	}

	// Relabel
	float cnsh = (float) cnshift; float cnsdv = (float) sd;
	_remove_info_tag(hdr_out, rec, "CNSHIFT");
	bcf_update_info_float(hdr_out, rec, "CNSHIFT", &cnsh, 1);
	_remove_info_tag(hdr_out, rec, "CNSD");
	bcf_update_info_float(hdr_out, rec, "CNSD", &cnsdv, 1);
	_remove_info_tag(hdr_out, rec, "SUBTYPE");
	const char* subt = "CNV";
	bcf_update_info_string(hdr_out, rec, "SUBTYPE", subt);
	bcf_update_info_string(hdr_out, rec, "SVTYPE", cls.c_str());
	std::string const refAllele = ((rec->n_allele > 0) && (rec->d.allele != NULL)) ? std::string(rec->d.allele[0]) : std::string("N");
	std::string alleles = refAllele + ((cls == "DEL") ? ",<DEL>" : ((cls == "DUP") ? ",<DUP>" : ",<CNV>"));
	bcf_update_alleles_str(hdr_out, rec, alleles.c_str());

	// Genotype fields
	std::vector<std::string> ftarr(nsmpl, "PASS");
	for (int32_t i = 0; i < nsmpl; ++i) {
	  if ((!confident[i]) || (gqval[i] < 15)) ftarr[i] = "LowQual";
	}
	std::vector<const char*> strp(nsmpl);
	std::transform(ftarr.begin(), ftarr.end(), strp.begin(), cstyle_str());
	bcf_update_genotypes(hdr_out, rec, gts, nsmpl * 2);
	bcf_update_format_int32(hdr_out, rec, "CN", cnval, nsmpl);
	bcf_update_format_float(hdr_out, rec, "CNL", cnl, nsmpl * MAX_CN);
	if (biallelic) bcf_update_format_int32(hdr_out, rec, "PL", plval, nsmpl * 3);
	bcf_update_format_int32(hdr_out, rec, "GQ", gqval, nsmpl);
	bcf_update_format_string(hdr_out, rec, "FT", &strp[0], nsmpl);
	bcf_update_format_float(hdr_out, rec, "RDCN", rdcn, nsmpl);
      }
    }

    // Filter
    bool failgerm = false;
    if (!keep) failgerm = true;
    if (cnsdStore > c.maxsd) failgerm = true;
    if ((mpfrac < c.cnvmap) || (uqfrac < c.cnvmap)) failgerm = true;
    if (c.cnvmaxmiss < 1) {
      int32_t nvalid = 0;
      for (int32_t i = 0; i < nsmpl; ++i) if (validSmpl[i]) ++nvalid;
      if ((nploidy == 0) || ((double) (nploidy - nvalid) / (double) nploidy > c.cnvmaxmiss)) failgerm = true;
    }
    if ((refined) && (ncar >= 10) && (c.hwe > 0) && (ficStore < 0) && (hwepvalStore < c.hwe)) failgerm = true;
    if ((refined) && (c.cnvmaxaf < 1) && ((outSvtype == "DEL") || (hapOnly)) && (afStore > c.cnvmaxaf)) failgerm = true;
    if ((keep) && (!failgerm)) {
      int32_t fltid = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "PASS");
      bcf_update_filter(hdr_out, rec, &fltid, 1);
    }

    if (cnval != NULL) free(cnval);
    if (rdcn != NULL) free(rdcn);
    if (gqval != NULL) free(gqval);
    if (cnl != NULL) free(cnl);
    free(gts);
    free(plval);
    return failgerm;
  }

  template<typename TFilterConfig>
  inline int
  filterRun(TFilterConfig const& c) {

    // Load bcf file
    htsFile* ifile = hts_open(c.vcffile.string().c_str(), "r");
    bcf_hdr_t* hdr = bcf_hdr_read(ifile);

    // CNV record index
    TCnvIndex cnvIdx;
    if ((c.filter == "somatic") && (bcf_hdr_id2int(hdr, BCF_DT_ID, "RDCN") >= 0)) _indexCNV(c, cnvIdx);

    // Sample sex
    SexModel sm;
    if ((c.filter == "germline") && (c.sexArg != "none")) _sexChromosomes(hdr, sm);
    if ((c.filter == "germline") && (c.sexArg != "none") && (sm.xTid != -1)) {
      int32_t nsmplHdr = bcf_hdr_nsamples(hdr);
      sm.sex.assign(nsmplHdr, 0);
      if (c.sexArg == "auto") _inferSexFromCallset(c.vcffile.string(), hdr, sm);
      else {
	std::ifstream sexFile(c.sexArg.c_str());
	if (!sexFile.is_open()) {
	  std::cerr << "Sex file cannot be opened: " << c.sexArg << std::endl;
	  return 1;
	}
	std::map<std::string, uint8_t> sexMap;
	std::string line;
	while (std::getline(sexFile, line)) {
	  std::vector<std::string> tokens;
	  boost::split(tokens, line, boost::is_any_of("\t ,"), boost::token_compress_on);
	  if (tokens.size() < 2) continue;
	  std::string sx = boost::to_lower_copy(tokens[1]);
	  if ((sx == "male") || (sx == "m") || (sx == "1")) sexMap[tokens[0]] = 1;
	  else if ((sx == "female") || (sx == "f") || (sx == "2")) sexMap[tokens[0]] = 2;
	}
	for(int32_t i = 0; i < nsmplHdr; ++i) {
	  if (sexMap.find(hdr->samples[i]) != sexMap.end()) sm.sex[i] = sexMap[hdr->samples[i]];
	}
      }
      int32_t nMale = 0;
      int32_t nFemale = 0;
      for(int32_t i = 0; i < nsmplHdr; ++i) {
	if (sm.sex[i] == 1) ++nMale;
	else if (sm.sex[i] == 2) ++nFemale;
      }
      std::cerr << '[' << boost::posix_time::to_simple_string(boost::posix_time::second_clock::local_time()) << "] Sample sex: " << nMale << " male, " << nFemale << " female, " << (nsmplHdr - nMale - nFemale) << " unknown" << std::endl;
    }
    
    // Open output VCF file
    std::string fmtout = "wb";
    if (c.outfile.string() == "-") fmtout = "w";
    htsFile *ofile = hts_open(c.outfile.string().c_str(), fmtout.c_str());
    bcf_hdr_t *hdr_out = bcf_hdr_dup(hdr);
    if (c.filter == "somatic") {
      bcf_hdr_remove(hdr_out, BCF_HL_INFO, "RDRATIO");
      bcf_hdr_append(hdr_out, "##INFO=<ID=RDRATIO,Number=1,Type=Float,Description=\"Read-depth ratio of tumor vs. normal.\">");
      bcf_hdr_remove(hdr_out, BCF_HL_INFO, "SOMATIC");
      bcf_hdr_append(hdr_out, "##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic structural variant.\">");
      bcf_hdr_append(hdr_out, "##INFO=<ID=ALLELIC,Number=0,Type=Flag,Description=\"Somatic allele-specific CN (e.g., copy-neutral LOH).\">");
      bcf_hdr_remove(hdr_out, BCF_HL_INFO, "PGERM");
      bcf_hdr_append(hdr_out, "##INFO=<ID=PGERM,Number=1,Type=Float,Description=\"Prob. of equal tumor and control copy-number.\">");
      bcf_hdr_remove(hdr_out, BCF_HL_INFO, "CNDIFF");
      bcf_hdr_append(hdr_out, "##INFO=<ID=CNDIFF,Number=1,Type=Float,Description=\"Absolute tumor-control copy-number difference.\">");
      if (c.softFilter) {
	bcf_hdr_append(hdr_out, "##FILTER=<ID=FailDellyFilter,Description=\"Failed delly filter.\">");
	bcf_hdr_append(hdr_out, "##FILTER=<ID=FailSomatic,Description=\"Failed somatic filter (likely germline variant).\">");
      }
    } else if (c.filter == "germline") {
      bcf_hdr_remove(hdr_out, BCF_HL_INFO, "RDRATIO");
      bcf_hdr_append(hdr_out, "##INFO=<ID=RDRATIO,Number=1,Type=Float,Description=\"Read-depth ratio of SV carrier vs. non-carrier.\">");
      const char* popTags[] = {"AFmle","ACmle","GFmle","FIC","RSQ","HWEpval"};
      for(int t=0; t<6; ++t) bcf_hdr_remove(hdr_out, BCF_HL_INFO, popTags[t]);
      bcf_hdr_append(hdr_out, "##INFO=<ID=AFmle,Number=1,Type=Float,Description=\"AF estimated from genotype likelihoods.\">");
      bcf_hdr_append(hdr_out, "##INFO=<ID=ACmle,Number=1,Type=Integer,Description=\"Allele count estimated from genotype likelihoods.\">");
      bcf_hdr_append(hdr_out, "##INFO=<ID=GFmle,Number=G,Type=Float,Description=\"GT frequencies estimated from GLs.\">");
      bcf_hdr_append(hdr_out, "##INFO=<ID=FIC,Number=1,Type=Float,Description=\"Inbreeding coefficient.\">");
      bcf_hdr_append(hdr_out, "##INFO=<ID=RSQ,Number=1,Type=Float,Description=\"Imputation quality R^2.\">");
      bcf_hdr_append(hdr_out, "##INFO=<ID=HWEpval,Number=1,Type=Float,Description=\"HWE likelihood-ratio test p-value.\">");
      bcf_hdr_remove(hdr_out, BCF_HL_INFO, "CNSHIFT");
      bcf_hdr_append(hdr_out, "##INFO=<ID=CNSHIFT,Number=1,Type=Float,Description=\"Estimated CN shift.\">");
      bcf_hdr_remove(hdr_out, BCF_HL_INFO, "CNSD");
      bcf_hdr_append(hdr_out, "##INFO=<ID=CNSD,Number=1,Type=Float,Description=\"CN standard deviation.\">");
      bcf_hdr_remove(hdr_out, BCF_HL_INFO, "SUBTYPE");
      bcf_hdr_append(hdr_out, "##INFO=<ID=SUBTYPE,Number=1,Type=String,Description=\"Structural variant subtype.\">");
      if (bcf_hdr_id2int(hdr_out, BCF_DT_ID, "PL") < 0) bcf_hdr_append(hdr_out, "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods.\">");
      if (bcf_hdr_id2int(hdr_out, BCF_DT_ID, "DEL") < 0) bcf_hdr_append(hdr_out, "##ALT=<ID=DEL,Description=\"Deletion\">");
      if (bcf_hdr_id2int(hdr_out, BCF_DT_ID, "DUP") < 0) bcf_hdr_append(hdr_out, "##ALT=<ID=DUP,Description=\"Duplication\">");
      if (c.softFilter) {
	bcf_hdr_append(hdr_out, "##FILTER=<ID=RedundantSV,Description=\"Redundant SV site.\">");
	bcf_hdr_append(hdr_out, "##FILTER=<ID=FailDellyFilter,Description=\"Failed delly filter.\">");
	bcf_hdr_append(hdr_out, "##FILTER=<ID=FailGermline,Description=\"Failed germline filter.\">");
      }
    }
    if (bcf_hdr_write(ofile, hdr_out) != 0) std::cerr << "Error: Failed to write BCF header!" << std::endl;

    // VCF fields
    int32_t nsvend = 0;
    int32_t* svend = NULL;
    int32_t npos2 = 0;
    int32_t* pos2 = NULL;
    int32_t naid = 0;
    int32_t* aidp = NULL;
    int32_t nnal = 0;
    int32_t* nalp = NULL;
    int32_t nchr2 = 0;
    char* chr2 = NULL;
    int32_t nrsq = 0;
    float* rsqbuf = NULL;
    int32_t nsvt = 0;
    char* svt = NULL;
    int32_t ninslen = 0;
    int32_t* inslen = NULL;
    int ngt = 0;
    int32_t* gt = NULL;
    int ngq = 0;
    int32_t* gq = NULL;
    float* gqf = NULL;
    int nrc = 0;
    int32_t* rc = NULL;
    int nrcl = 0;
    int32_t* rcl = NULL;
    int nrcr = 0;
    int32_t* rcr = NULL;
    int ndv = 0;
    int32_t* dv = NULL;
    int ndr = 0;
    int32_t* dr = NULL;
    int nrv = 0;
    int32_t* rv = NULL;
    int nrr = 0;
    int32_t* rr = NULL;
    int npl = 0;
    int32_t* pl = NULL;
    bool germline = false;
    if (c.filter == "germline") germline = true;

    // Redundant-SV collapse window (germline only)
    bool collapse = ((germline) && (!c.noCollapse));
    std::vector<RedRec> redWin;
    int32_t redChrom = -1;
    int32_t redId = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "RedundantSV");

    // Parse BCF
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    std::cerr << '[' << boost::posix_time::to_simple_string(now) << "] " << "Filtering VCF/BCF file" << std::endl;
    int32_t const locusWindow = 50000;
    int32_t const multiMinAlleles = 6;
    bool locusModel = ((germline) && (c.longread) && (!c.noRefine));
    bool somaticLocus = (!germline);
    std::deque<LocusRecord> pend;
    typedef std::pair<int32_t, int32_t> TLocusKey;   // chromosome, ALLELEID
    typedef std::map<TLocusKey, LocusGroup> TLocusMap;
    TLocusMap locusMap;
    bool eof = false;
    int32_t lastRid = -1;
    int32_t lastPos = -1;
    TLocusKey doneLocus = std::make_pair(-1, -1);
    LocusAllele* lall = NULL;
    bcf1_t* rec = NULL;
    while (true) {
      if (rec != NULL) bcf_destroy(rec);
      rec = NULL;
      lall = NULL;
      if (doneLocus.second >= 0) locusMap.erase(doneLocus);
      doneLocus = std::make_pair(-1, -1);
      while (true) {
	if (!pend.empty()) {
	  if (pend.front().alleleid < 0) break;
	  LocusGroup& grp = locusMap[std::make_pair(pend.front().rec->rid, pend.front().alleleid)];
	  if ((grp.computed) || (grp.seen >= grp.nallele) || (eof) || (lastRid != pend.front().rec->rid) || (lastPos > grp.firstPos + locusWindow)) break;
	} else if (eof) break;
	LocusRecord lr;
	lr.rec = bcf_init1();
	lr.alleleid = -1;
	lr.midx = -1;
	if (bcf_read(ifile, hdr, lr.rec) != 0) {
	  bcf_destroy(lr.rec);
	  eof = true;
	  continue;
	}
	bcf_unpack(lr.rec, BCF_UN_INFO);
	lastRid = lr.rec->rid;
	lastPos = lr.rec->pos;
	if ((locusModel) || (somaticLocus)) {
	  int32_t aid = -1;
	  int32_t nal = 1;
	  if (bcf_get_info_int32(hdr, lr.rec, "ALLELEID", &aidp, &naid) > 0) aid = *aidp;
	  if (bcf_get_info_int32(hdr, lr.rec, "NALLELE", &nalp, &nnal) > 0) nal = *nalp;
	  if ((aid >= 0) && (nal > 1)) {
	    // Allele records
	    TLocusKey key = std::make_pair(lr.rec->rid, aid);
	    TLocusMap::iterator itL = locusMap.find(key);
	    if ((itL == locusMap.end()) || ((!itL->second.computed) && (lr.rec->pos <= itL->second.firstPos + locusWindow))) {
	      LocusGroup& grp = locusMap[key];
	      if (!grp.nallele) {
		grp.nallele = nal;
		grp.firstPos = lr.rec->pos;
	      }
	      ++grp.seen;
	      lr.alleleid = aid;
	      if (locusModel) {
		LocusAllele la;
		if (_locusAllele(c, hdr, lr.rec, sm, la)) {
		  lr.midx = grp.member.size();
		  grp.member.push_back(la);
		}
	      }
	      if ((somaticLocus) && (_controlCarrier(c, hdr, lr.rec))) {
		int32_t* lenp = NULL;
		int nlen = 0;
		if (bcf_get_info_int32(hdr, lr.rec, "SVLEN", &lenp, &nlen) > 0) grp.controlLen.push_back(*lenp);
		if (lenp != NULL) free(lenp);
	      }
	    }
	  }
	}
	pend.push_back(lr);
      }
      if (pend.empty()) break;
      rec = pend.front().rec;
      bool locusGermline = false;
      if (pend.front().alleleid >= 0) {
	TLocusKey key = std::make_pair(rec->rid, pend.front().alleleid);
	LocusGroup& grp = locusMap[key];
	// Any match in the control?
	int32_t* lenp = NULL;
	int nlen = 0;
	int32_t recLen = 0;
	if (bcf_get_info_int32(hdr, rec, "SVLEN", &lenp, &nlen) > 0) recLen = *lenp;
	if (lenp != NULL) free(lenp);
	for(uint32_t k = 0; k < grp.controlLen.size(); ++k) {
	  if (std::abs(recLen - grp.controlLen[k]) < c.alleleDiff) locusGermline = true;
	}
	if ((locusModel) && (!grp.computed)) {
	  _estLocusPosterior(grp.member);
	  for(uint32_t k = 0; k < grp.member.size(); ++k) {
	    std::vector<int32_t>().swap(grp.member[k].pl);
	    std::vector<int8_t>().swap(grp.member[k].dos);
	    std::vector<uint8_t>().swap(grp.member[k].ploidy);
	  }
	  grp.computed = true;
	}
	if (pend.front().midx >= 0) lall = &grp.member[pend.front().midx];
	++grp.served;
	if (grp.served >= grp.seen) doneLocus = key;
      }
      pend.pop_front();

      // Redundant SVs
      bcf_get_info_string(hdr, rec, "SVTYPE", &svt, &nsvt);
      bool cnvRec = ((germline) && (std::string(svt) == "CNV"));
      if (collapse) {
	if (rec->rid != redChrom) {
	  _flushRedundancy(redWin, 0, true, ofile, hdr_out, c.softFilter, redId); redChrom = rec->rid;
	}
	else {
	  if (!cnvRec) _flushRedundancy(redWin, rec->pos - c.rdist, false, ofile, hdr_out, c.softFilter, redId);
	}
      }

      // Check size and PASS
      bcf_get_info_int32(hdr, rec, "END", &svend, &nsvend);
      bool pass = true;
      if (c.filterForPass) pass = (bcf_has_filter(hdr, rec, const_cast<char*>("PASS"))==1);
      int32_t svlen = 1;
      if (svend != NULL) svlen = *svend - rec->pos;

      // Germline CNV
      if ((germline) && (std::string(svt) == "CNV")) {
	if ((pass) && (svlen >= c.minsize) && (svlen <= c.maxsize)) {
	  bcf_unpack(rec, BCF_UN_ALL);
	  bool cnprecise = (bcf_get_info_flag(hdr, rec, "PRECISE", 0, 0) > 0);
	  std::vector<int8_t> cdos;
	  int32_t cdosac = 0, cdosncalled = 0;
	  std::string cnsvt = "CNV";
	  bool failgerm = _filterGermlineCNV(c, hdr, hdr_out, rec, sm, cdos, cdosac, cdosncalled, cnsvt);
	  if (!failgerm) {
	    if (collapse) {
	      // Collect CNV
	      RedRec rr;
	      rr.rec = bcf_dup(rec);
	      rr.svtype = cnsvt;
	      rr.spos = rec->pos;
	      rr.epos = (svend != NULL) ? (*svend) : rec->pos;
	      rr.len = std::abs(svlen);
	      rr.qual = rec->qual;
	      rr.precise = cnprecise;
	      rr.rsq = (bcf_get_info_float(hdr_out, rec, "RSQ", &rsqbuf, &nrsq) > 0) ? (*rsqbuf) : -1;
	      rr.eligible = true;
	      rr.redundant = false;
	      rr.dos.swap(cdos);
	      rr.ac = cdosac;
	      rr.ncalled = cdosncalled;
	      // Collapse
	      for(std::vector<RedRec>::iterator wit = redWin.begin(); wit != redWin.end(); ++wit) {
		if ((!wit->eligible) || (wit->redundant)) continue;
		if (_redReciprocal(rr, *wit, c.recCnv)) {
		  double r2 = _dosageR2(rr.dos, wit->dos, c.rminshared);
		  if (r2 >= (double) c.rcorr) {
		    if (_redBetter(rr, *wit)) wit->redundant = true;
		    else {
		      rr.redundant = true;
		      break;
		    }
		  }
		}
	      }
	      redWin.push_back(rr);
	    } else bcf_write1(ofile, hdr_out, rec);
	  } else if (c.softFilter) {
	    int32_t tmpi = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "FailGermline");
	    bcf_update_filter(hdr_out, rec, &tmpi, 1);
	    if (collapse) {
	      RedRec rr;
	      rr.rec = bcf_dup(rec);
	      rr.svtype = cnsvt;
	      rr.spos = rec->pos;
	      rr.epos = (svend != NULL) ? (*svend) : rec->pos;
	      rr.len = 0;
	      rr.qual = rec->qual;
	      rr.precise = cnprecise;
	      rr.rsq = -1;
	      rr.eligible = false;
	      rr.redundant = false;
	      rr.ac = 0;
	      rr.ncalled = 0;
	      redWin.push_back(rr);
	    } else bcf_write1(ofile, hdr_out, rec);
	  }
	} else if (c.softFilter) {
	  int32_t tmpi = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "FailDellyFilter");
	  bcf_update_filter(hdr_out, rec, &tmpi, 1);
	  if (collapse) {
	    RedRec rr;
	    rr.rec = bcf_dup(rec);
	    rr.svtype = "CNV";
	    rr.spos = rec->pos;
	    rr.epos = (svend != NULL) ? (*svend) : rec->pos;
	    rr.len = 0;
	    rr.qual = rec->qual;
	    rr.precise = false;
	    rr.rsq = -1;
	    rr.eligible = false;
	    rr.redundant = false;
	    rr.ac = 0;
	    rr.ncalled = 0;
	    redWin.push_back(rr);
	  } else bcf_write1(ofile, hdr_out, rec);
	}
	continue;
      }

      // Somatic CNV
      if (std::string(svt) == "CNV") {
	// CNV span mappability and uniqueness (same gate as the germline CNV filter)
	float mpfrac = 1;
	float uqfrac = 1;
	float* mpval = NULL; int32_t nmp = 0;
	float* uqval = NULL; int32_t nuq = 0;
	if (bcf_get_info_float(hdr, rec, "MP", &mpval, &nmp) > 0) mpfrac = mpval[0];
	if (bcf_get_info_float(hdr, rec, "UNIQ", &uqval, &nuq) > 0) uqfrac = uqval[0];
	if (mpval != NULL) free(mpval);
	if (uqval != NULL) free(uqval);
	bool const mapOk = ((mpfrac >= c.cnvmap) && ((uqfrac < 0) || (uqfrac >= c.cnvmap)));
	if ((pass) && (mapOk) && (svlen >= c.minsize) && (svlen <= c.maxsize)) {
	  bcf_unpack(rec, BCF_UN_ALL);
	  bool failsom = _filterSomaticCNV(c, hdr, hdr_out, rec, cnvIdx);
	  if (!failsom) bcf_write1(ofile, hdr_out, rec);
	  else if (c.softFilter) {
	    int32_t tmpi = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "FailSomatic");
	    bcf_update_filter(hdr_out, rec, &tmpi, 1);
	    bcf_write1(ofile, hdr_out, rec);
	  }
	} else if (c.softFilter) {
	  int32_t tmpi = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "FailDellyFilter");
	  bcf_update_filter(hdr_out, rec, &tmpi, 1);
	  bcf_write1(ofile, hdr_out, rec);
	}
	continue;
      }

      // SVs
      int32_t inslenVal = 0;
      if (bcf_get_info_int32(hdr, rec, "INSLEN", &inslen, &ninslen) > 0) inslenVal = *inslen;
      if ((rec->qual >= c.qualthres) && (pass) && ((std::string(svt) == "BND") ||((std::string(svt) == "INS") && (inslenVal >= c.minsize) && (inslenVal <= c.maxsize)) || ((std::string(svt) != "BND") && (std::string(svt) != "INS") && (svlen >= c.minsize) && (svlen <= c.maxsize)))) {
	// Check genotypes
	bcf_unpack(rec, BCF_UN_ALL);
	bool precise = false;
	if (bcf_get_info_flag(hdr, rec, "PRECISE", 0, 0) > 0) precise = true;
	int32_t ngtVal = bcf_get_format_int32(hdr, rec, "GT", &gt, &ngt);
	int32_t nsmpl = bcf_hdr_nsamples(hdr);
	int32_t gtStride = (ngtVal > 0) ? (ngtVal / nsmpl) : 0;
	// Multi-allelic locus
	int32_t alleleIdVal = -1;
	int32_t nAlleleVal = 1;
	if (bcf_get_info_int32(hdr, rec, "ALLELEID", &aidp, &naid) > 0) alleleIdVal = *aidp;
	if (bcf_get_info_int32(hdr, rec, "NALLELE", &nalp, &nnal) > 0) nAlleleVal = *nalp;
	bool multiAllelic = ((c.longread) && (nAlleleVal > 1) && (std::string(svt) != "INV") && (std::string(svt) != "BND"));
	if (!multiAllelic) alleleIdVal = -1;

	// Sample ploidy
	int32_t rid2 = rec->rid;
	int32_t pos2Val = (svend != NULL) ? (*svend) : rec->pos;
	if (std::string(svt) == "BND") {
	  if (bcf_get_info_string(hdr, rec, "CHR2", &chr2, &nchr2) > 0) rid2 = bcf_hdr_name2id(hdr, chr2);
	  if (bcf_get_info_int32(hdr, rec, "POS2", &pos2, &npos2) > 0) pos2Val = *pos2;
	}
	std::vector<uint8_t> ploidy(nsmpl, 2);
	for (int i = 0; i < nsmpl; ++i) {
	  if ((germline) && (!sm.sex.empty())) ploidy[i] = _svPloidy(sm, sm.sex[i], rec->rid, rec->pos, rid2, pos2Val);
	  if ((gtStride == 1) || ((gtStride > 1) && (gt[i*gtStride + 1] == bcf_int32_vector_end))) {
	    if (ploidy[i] == 2) ploidy[i] = 1;
	  }
	  if ((ploidy[i] == 0) && (gtStride > 0)) {
	    gt[i*gtStride] = bcf_gt_missing;
	    if (gtStride > 1) gt[i*gtStride + 1] = bcf_gt_missing;
	  }
	}
	if (_getFormatType(hdr, "GQ") == BCF_HT_INT) bcf_get_format_int32(hdr, rec, "GQ", &gq, &ngq);
	else if (_getFormatType(hdr, "GQ") == BCF_HT_REAL) bcf_get_format_float(hdr, rec, "GQ", &gqf, &ngq);
	bcf_get_format_int32(hdr, rec, "RC", &rc, &nrc);
	if (_isKeyPresent(hdr, "RCL")) bcf_get_format_int32(hdr, rec, "RCL", &rcl, &nrcl);
	if (_isKeyPresent(hdr, "RCR")) bcf_get_format_int32(hdr, rec, "RCR", &rcr, &nrcr);
	bcf_get_format_int32(hdr, rec, "DV", &dv, &ndv);
	bcf_get_format_int32(hdr, rec, "DR", &dr, &ndr);
	bcf_get_format_int32(hdr, rec, "RV", &rv, &nrv);
	bcf_get_format_int32(hdr, rec, "RR", &rr, &nrr);
	
	// Genotyped samples
	int32_t nCalledRaw = 0;
	for (int i = 0; i < nsmpl; ++i) {
	  if ((gtStride > 0) && (ploidy[i] > 0) && (!bcf_gt_is_missing(gt[i*gtStride]))) ++nCalledRaw;
	}

	// Population refinement from GLs
	bool refined = false;
	double hwepvalStore = 1;
	double ficStore = 0;
	int32_t nplVal = 0;
	if ((germline) && (!c.noRefine) && (rec->n_allele == 2)) nplVal = bcf_get_format_int32(hdr, rec, "PL", &pl, &npl);
	if (nplVal > 0) {
	  int32_t plStride = nplVal / nsmpl;
	  if (plStride >= 2) {
	    typedef std::vector<double> TGLs;
	    std::vector<TGLs> glVector;   // diploid samples
	    std::vector<TGLs> glPairs;    // haploid samples
	    std::vector<int32_t> glIndex(nsmpl, -1);
	    glVector.reserve(nsmpl);
	    for (int i = 0; i < nsmpl; ++i) {
	      if (ploidy[i] == 0) continue;
	      int32_t* plp = pl + i * plStride;
	      if ((plp[0] == bcf_int32_missing) || (plp[0] == bcf_int32_vector_end)) continue;
	      bool hapEncoded = ((plStride == 2) || (plp[2] == bcf_int32_vector_end) || (plp[2] == bcf_int32_missing));
	      if (ploidy[i] == 1) {
		// Haploid
		int32_t plRef = plp[0];
		int32_t plAlt = (hapEncoded) ? plp[1] : plp[2];
		if ((plAlt == bcf_int32_missing) || (plAlt == bcf_int32_vector_end)) continue;
		if (!hapEncoded) {
		  // Re-call the haploid GT
		  gt[i*gtStride] = bcf_gt_unphased((plAlt < plRef) ? 1 : 0);
		  gt[i*gtStride + 1] = bcf_int32_vector_end;
		}
		if (bcf_gt_is_missing(gt[i*gtStride])) continue;
		TGLs glPair(2);
		glPair[0] = std::pow((double) 10.0, (double) -plRef / 10.0);
		glPair[1] = std::pow((double) 10.0, (double) -plAlt / 10.0);
		glIndex[i] = -2 - (int32_t) glPairs.size();
		glPairs.push_back(glPair);
	      } else {
		if ((hapEncoded) || (plStride < 3)) continue;
		if ((bcf_gt_allele(gt[i*gtStride]) == -1) || (bcf_gt_allele(gt[i*gtStride + 1]) == -1)) continue;
		TGLs glTriple(3);
		for(int k = 0; k < 3; ++k) glTriple[k] = std::pow((double) 10.0, (double) -plp[k] / 10.0);
		glIndex[i] = (int32_t) glVector.size();
		glVector.push_back(glTriple);
	      }
	    }
	    if ((!glVector.empty()) || (!glPairs.empty())) {
	      refined = true;
	      double hweAF[2];
	      hweAF[0] = 0.5;
	      hweAF[1] = 0.5;
	      _estBiallelicAF(c, glVector, glPairs, hweAF);
	      double mleGTFreq[3];
	      mleGTFreq[0] = 0;
	      mleGTFreq[1] = 0;
	      mleGTFreq[2] = 0;
	      double Fic = 0;
	      double rsq = 0;
	      double pval = 1;
	      if (!glVector.empty()) {
		// GT frequency statistics on the diploid samples
		double dipAF[2];
		dipAF[0] = hweAF[0];
		dipAF[1] = hweAF[1];
		if (!glPairs.empty()) _estBiallelicAF(c, glVector, dipAF);
		_estBiallelicGTFreq(c, glVector, mleGTFreq);
		_estBiallelicFIC(glVector, dipAF, Fic);
		_estBiallelicHWE_LRT(glVector, dipAF, mleGTFreq, pval);
	      }
	      _estBiallelicRSQ(glVector, glPairs, hweAF, rsq);
	      hwepvalStore = pval;
	      ficStore = Fic;

	      // Posterior GQ
	      bool gqIsInt = (_getFormatType(hdr, "GQ") == BCF_HT_INT);
	      for (int i = 0; i < nsmpl; ++i) {
		if (glIndex[i] == -1) continue;
		double sampleGq = 0;
		if (glIndex[i] >= 0) {
		  TGLs const& gl = glVector[glIndex[i]];
		  double pp[3];
		  int bestIdx = 0;
		  for(int k = 0; k < 3; ++k) {
		    pp[k] = mleGTFreq[k] * gl[k];
		    if (gl[k] > gl[bestIdx]) bestIdx = k;
		  }
		  double sumPP = pp[0] + pp[1] + pp[2];
		  if (sumPP > 0) sampleGq = (double) -10.0 * std::log10((double) 1.0 - pp[bestIdx] / sumPP);
		} else {
		  TGLs const& gl = glPairs[-2 - glIndex[i]];
		  double pp[2];
		  pp[0] = hweAF[0] * gl[0];
		  pp[1] = hweAF[1] * gl[1];
		  int bestIdx = (gl[1] > gl[0]) ? 1 : 0;
		  double sumPP = pp[0] + pp[1];
		  if (sumPP > 0) sampleGq = (double) -10.0 * std::log10((double) 1.0 - pp[bestIdx] / sumPP);
		}
		if ((lall != NULL) && (lall->gq[i] >= 0)) sampleGq = lall->gq[i];
		if (sampleGq > 99) sampleGq = 99;
		if (sampleGq < 0) sampleGq = 0;
		// Read support for multi-allelic TR
		bool supported = false;
		if ((lall != NULL) && (nAlleleVal >= multiMinAlleles) && (rv != NULL) && (rr != NULL) && (nrv >= nsmpl) && (nrr >= nsmpl) && (!bcf_gt_is_missing(gt[i*gtStride]))) {
		  bool nonref = (bcf_gt_allele(gt[i*gtStride]) > 0);
		  if ((gtStride > 1) && (gt[i*gtStride + 1] != bcf_int32_vector_end) && (!bcf_gt_is_missing(gt[i*gtStride + 1])) && (bcf_gt_allele(gt[i*gtStride + 1]) > 0)) nonref = true;
		  if ((nonref) && (rv[i] >= c.multiAltReads) && ((double) rv[i] >= (double) c.multiAltFrac * (double) (rv[i] + rr[i]))) supported = true;
		}
		if ((!supported) && (sampleGq < ((multiAllelic) ? c.genogqMulti : c.genogq))) {
		  gt[i*gtStride] = bcf_gt_missing;
		  if ((gtStride > 1) && (gt[i*gtStride + 1] != bcf_int32_vector_end)) gt[i*gtStride + 1] = bcf_gt_missing;
		}
		if (gqIsInt) gq[i] = (int32_t) (sampleGq + 0.5);
		else gqf[i] = (float) sampleGq;
	      }
	      bcf_update_genotypes(hdr_out, rec, gt, ngtVal);
	      if (gqIsInt) bcf_update_format_int32(hdr_out, rec, "GQ", gq, nsmpl);
	      else bcf_update_format_float(hdr_out, rec, "GQ", gqf, nsmpl);

	      // Annotations
	      float afmle = (float) hweAF[1];
	      int32_t acmle = (int32_t) boost::math::iround(hweAF[1] * (double) (2 * glVector.size() + glPairs.size()));
	      float gfmle[3]; gfmle[0] = (float) mleGTFreq[0]; gfmle[1] = (float) mleGTFreq[1]; gfmle[2] = (float) mleGTFreq[2];
	      float ficv = (float) Fic;
	      float rsqv = (float) rsq;
	      float hwev = (float) pval;
	      _remove_info_tag(hdr_out, rec, "AFmle");
	      bcf_update_info_float(hdr_out, rec, "AFmle", &afmle, 1);
	      _remove_info_tag(hdr_out, rec, "ACmle");
	      bcf_update_info_int32(hdr_out, rec, "ACmle", &acmle, 1);
	      _remove_info_tag(hdr_out, rec, "GFmle");
	      bcf_update_info_float(hdr_out, rec, "GFmle", &gfmle, 3);
	      _remove_info_tag(hdr_out, rec, "FIC");
	      bcf_update_info_float(hdr_out, rec, "FIC", &ficv, 1);
	      _remove_info_tag(hdr_out, rec, "RSQ");
	      bcf_update_info_float(hdr_out, rec, "RSQ", &rsqv, 1);
	      _remove_info_tag(hdr_out, rec, "HWEpval");
	      bcf_update_info_float(hdr_out, rec, "HWEpval", &hwev, 1);
	    }
	  }
	} else if ((germline) && (!sm.sex.empty()) && (gtStride > 0)) {
	  // No likelihoods
	  bcf_update_genotypes(hdr_out, rec, gt, ngtVal);
	}
	std::vector<float> rcraw;
	std::vector<float> rcControl;
	std::vector<float> rcTumor;
	std::vector<float> rcAlt;
	std::vector<float> rRefVar;
	std::vector<float> rAltVar;
	uint32_t nCount = 0;
	uint32_t tCount = 0;
	uint32_t controlpass = 0;
	uint32_t tumorpass = 0;
	std::vector<int32_t> controlCov;
	float tumorVaf = 0;
	int32_t ac[2];
	ac[0] = 0;
	ac[1] = 0;
	int32_t ncar = 0;
	int32_t nEligible = 0;
	for (int i = 0; i < nsmpl; ++i) {
	  if (ploidy[i] > 0) ++nEligible;
	  if (gtStride == 0) continue;
	  int32_t g0 = gt[i*gtStride];
	  int32_t g1 = (gtStride > 1) ? gt[i*gtStride + 1] : bcf_int32_vector_end;
	  bool haploid = (g1 == bcf_int32_vector_end);
	  if ((bcf_gt_is_missing(g0)) || ((!haploid) && (bcf_gt_is_missing(g1)))) continue;
	  int32_t a0 = bcf_gt_allele(g0);
	  int32_t a1 = (haploid) ? 0 : bcf_gt_allele(g1);
	  if ((a0 < 0) || (a0 > 1) || (a1 < 0) || (a1 > 1)) continue;
	  {
	    int gt_type = a0 + a1;
	    ++ac[a0];
	    if (!haploid) ++ac[a1];
	    if (gt_type >= 1) ++ncar;
	    if ((germline) || (c.controlSet.find(hdr->samples[i]) != c.controlSet.end())) {
	      // Control or population genomics
	      ++nCount;
	      if (gt_type == 0) {
		rcraw.push_back(rc[i]);
		if ((rcl != NULL) && (rcr != NULL) && (rcl[i] + rcr[i] != 0)) rcControl.push_back((float) rc[i] / ((float) (rcl[i] + rcr[i])));
		else rcControl.push_back(rc[i]);
		float rVar = 0;
		if (!precise) rVar = (float) dv[i] / (float) (dr[i] + dv[i]);
		else rVar = (float) rv[i] / (float) (rr[i] + rv[i]);
		rRefVar.push_back(rVar);
		if (rVar <= c.controlcont) ++controlpass;
		if (!precise) controlCov.push_back(dr[i] + dv[i]);
		else controlCov.push_back(rr[i] + rv[i]);
	      } else if ((germline) && (gt_type >= 1)) {
		if ((rcl != NULL) && (rcr != NULL) && (rcl[i] + rcr[i] != 0)) rcAlt.push_back((float) rc[i] / ((float) (rcl[i] + rcr[i])));
		else rcAlt.push_back(rc[i]);
		float rVar = 0;
		if (!precise) rVar = (float) dv[i] / (float) (dr[i] + dv[i]);
		else rVar = (float) rv[i] / (float) (rr[i] + rv[i]);
		rAltVar.push_back(rVar);
	      }
	    } else if ((!germline) && (c.tumorSet.find(hdr->samples[i]) != c.tumorSet.end())) {
	      // Tumor
	      ++tCount;
	      if ((rcl != NULL) && (rcr != NULL) && (rcl[i] + rcr[i] != 0)) rcTumor.push_back((float) rc[i] / ((float) (rcl[i] + rcr[i])));
	      else rcTumor.push_back(rc[i]);
	      float vaf = 0;
	      if (!precise) {
		if (dr[i] + dv[i] > 0) vaf = (float) dv[i] / (float) (dr[i] + dv[i]);
		if ((vaf >= c.altaf) && (dr[i] + dv[i] >= c.coverage)) ++tumorpass;
	      } else {
		if (rr[i] + rv[i] > 0) vaf = (float) rv[i] / (float) (rr[i] + rv[i]);
		if ((vaf >= c.altaf) && (rr[i] + rv[i] >= c.coverage)) ++tumorpass;
	      }
	      if (vaf > tumorVaf) tumorVaf = vaf;
	    }
	  }
	}
	if (c.filter == "somatic") {
	  float genotypeRatio = (float) (nCount + tCount) / (float) (c.controlSet.size() + c.tumorSet.size());
	  bool controlpower = true;
	  for(uint32_t k = 0; k < controlCov.size(); ++k) {
	    if (std::pow(1.0 - tumorVaf, (double) controlCov[k]) > c.pmiss) controlpower = false;
	  }
	  if ((controlpass) && (tumorpass) && (controlpass == nCount) && (controlpower) && (!locusGermline) && (genotypeRatio >= c.ratiogeno)) {
	    float rccontrolmed = 0;
	    getMedian(rcControl.begin(), rcControl.end(), rccontrolmed);
	    float rctumormed = 0;
	    getMedian(rcTumor.begin(), rcTumor.end(), rctumormed);
	    float rdRatio = 1;
	    if (rccontrolmed != 0) rdRatio = rctumormed/rccontrolmed;
	    _remove_info_tag(hdr_out, rec, "RDRATIO");
	    bcf_update_info_float(hdr_out, rec, "RDRATIO", &rdRatio, 1);
	    _remove_info_tag(hdr_out, rec, "SOMATIC");
	    bcf_update_info_flag(hdr_out, rec, "SOMATIC", NULL, 1);
	    bcf_write1(ofile, hdr_out, rec);
	  } else if (c.softFilter) {
	    int32_t tmpi = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "FailSomatic");
	    bcf_update_filter(hdr_out, rec, &tmpi, 1);
	    bcf_write1(ofile, hdr_out, rec);
	  } 
	} else if (c.filter == "germline") {
	  float genotypeRatio = (nEligible > 0) ? ((float) (nCount + tCount) / (float) nEligible) : 0;
	  if ((multiAllelic) && (nEligible > 0)) genotypeRatio = (float) nCalledRaw / (float) nEligible;
	  float rrefvarpercentile = 0;
	  if (!rRefVar.empty()) getPercentile(rRefVar, 0.9, rrefvarpercentile);
	  float raltvarmed = 0;
	  if (!rAltVar.empty()) getMedian(rAltVar.begin(), rAltVar.end(), raltvarmed);
	  float rccontrolmed = 0;
	  if (!rcControl.empty()) getMedian(rcControl.begin(), rcControl.end(), rccontrolmed);
	  float rcaltmed = 0;
	  if (!rcAlt.empty()) getMedian(rcAlt.begin(), rcAlt.end(), rcaltmed);
	  float rdRatio = 1;
	  if (rccontrolmed != 0) rdRatio = rcaltmed/rccontrolmed;
	  float af = (float) ac[1] / (float) (ac[0] + ac[1]);

	  bool failgerm = false;
	  if (!((af>0) && (raltvarmed >= c.altaf) && (genotypeRatio >= c.ratiogeno))) failgerm = true;
	  if ((std::string(svt)=="DEL") && (svlen >= c.rdMinSize) && (rdRatio > c.rddel)) failgerm = true;
	  if ((std::string(svt)=="DUP") && (svlen >= c.rdMinSize) && (rdRatio < c.rddup)) failgerm = true;
	  if ((!multiAllelic) && (std::string(svt)!="DEL") && (std::string(svt)!="DUP") && (rrefvarpercentile > 0)) failgerm = true;
	  if ((!multiAllelic) && (refined) && (ncar >= 10) && (c.hwe > 0) && (ficStore < 0) && (hwepvalStore < c.hwe)) failgerm = true;
	  if (!failgerm) {
	    _remove_info_tag(hdr_out, rec, "RDRATIO");
	    bcf_update_info_float(hdr_out, rec, "RDRATIO", &rdRatio, 1);
	    if (collapse) {
	      // Enqueue as a collapsable record
	      RedRec rr;
	      rr.rec = bcf_dup(rec);
	      rr.svtype = std::string(svt);
	      rr.alleleid = alleleIdVal;
	      rr.spos = rec->pos;
	      rr.epos = (svend != NULL) ? (*svend) : rec->pos;
	      rr.len = (rr.svtype == "INS") ? inslenVal : std::abs(svlen);
	      rr.qual = rec->qual;
	      rr.precise = precise;
	      rr.eligible = true;
	      rr.redundant = false;
	      int32_t nsmpl = bcf_hdr_nsamples(hdr);
	      rr.dos.assign(nsmpl, (int8_t) -1);
	      rr.ac = 0; rr.ncalled = 0;
	      for (int i = 0; i < nsmpl; ++i) {
		if (gtStride == 0) break;
		int32_t g0 = gt[i*gtStride];
		int32_t g1 = (gtStride > 1) ? gt[i*gtStride + 1] : bcf_int32_vector_end;
		bool haploid = (g1 == bcf_int32_vector_end);
		if ((bcf_gt_is_missing(g0)) || ((!haploid) && (bcf_gt_is_missing(g1)))) continue;
		int a0 = bcf_gt_allele(g0);
		int a1 = (haploid) ? 0 : bcf_gt_allele(g1);
		if ((a0 >= 0) && (a1 >= 0)) {
		  int8_t d = (int8_t) ((a0 > 0 ? 1 : 0) + (a1 > 0 ? 1 : 0));
		  rr.dos[i] = d;
		  ++rr.ncalled;
		  rr.ac += d;
		}
	      }
	      // Collapse
	      for(std::vector<RedRec>::iterator wit = redWin.begin(); wit != redWin.end(); ++wit) {
		if ((!wit->eligible) || (wit->redundant)) continue;
		if (_redProximal(rr, *wit, c.rdist, c.rsize)) {
		  double r2 = _dosageR2(rr.dos, wit->dos, c.rminshared);
		  if (r2 >= (double) c.rcorr) {
		    if (_redBetter(rr, *wit)) wit->redundant = true;
		    else {
		      rr.redundant = true;
		      break;
		    }
		  }
		}
	      }
	      redWin.push_back(rr);
	    } else bcf_write1(ofile, hdr_out, rec);
	  } else if (c.softFilter) {
	    int32_t tmpi = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "FailGermline");
	    bcf_update_filter(hdr_out, rec, &tmpi, 1);
	    if (collapse) {
	      RedRec rr;
	      rr.rec = bcf_dup(rec);
	      rr.svtype = std::string(svt);
	      rr.alleleid = alleleIdVal;
	      rr.spos = rec->pos;
	      rr.epos = (svend != NULL) ? (*svend) : rec->pos;
	      rr.len = 0; rr.qual = rec->qual; rr.precise = precise;
	      rr.eligible = false; rr.redundant = false; rr.ac = 0; rr.ncalled = 0;
	      redWin.push_back(rr);
	    } else bcf_write1(ofile, hdr_out, rec);
	  }
	}
      } else if (c.softFilter) {
	int32_t tmpi = bcf_hdr_id2int(hdr_out, BCF_DT_ID, "FailDellyFilter");
	bcf_update_filter(hdr_out, rec, &tmpi, 1);
	if (collapse) {
	  RedRec rr;
	  rr.rec = bcf_dup(rec);
	  rr.svtype = std::string(svt);
	  rr.spos = rec->pos;
	  rr.epos = (svend != NULL) ? (*svend) : rec->pos;
	  rr.len = 0; rr.qual = rec->qual; rr.precise = false;
	  rr.eligible = false; rr.redundant = false; rr.ac = 0; rr.ncalled = 0;
	  redWin.push_back(rr);
	} else bcf_write1(ofile, hdr_out, rec);
      }
    }
    
    // Remaining records?
    if (collapse) _flushRedundancy(redWin, 0, true, ofile, hdr_out, c.softFilter, redId);
    if (rec != NULL) bcf_destroy(rec);

    // Clean-up
    if (svend != NULL) free(svend);
    if (pos2 != NULL) free(pos2);
    if (chr2 != NULL) free(chr2);
    if (aidp != NULL) free(aidp);
    if (nalp != NULL) free(nalp);
    if (rsqbuf != NULL) free(rsqbuf);
    if (svt != NULL) free(svt);
    if (inslen != NULL) free(inslen);
    if (gt != NULL) free(gt);
    if (gq != NULL) free(gq);
    if (gqf != NULL) free(gqf);
    if (rc != NULL) free(rc);
    if (rcl != NULL) free(rcl);
    if (rcr != NULL) free(rcr);
    if (dv != NULL) free(dv);
    if (dr != NULL) free(dr);
    if (rv != NULL) free(rv);
    if (rr != NULL) free(rr);
    if (pl != NULL) free(pl);
    
    // Close output VCF
    bcf_hdr_destroy(hdr_out);
    hts_close(ofile);
    
    // Build index
    if (c.outfile.string() != "-") bcf_index_build(c.outfile.string().c_str(), 14);
    
    // Close VCF
    bcf_hdr_destroy(hdr);
    bcf_close(ifile);

    // End
    now = boost::posix_time::second_clock::local_time();
    std::cerr << '[' << boost::posix_time::to_simple_string(now) << "] Done." << std::endl;
    
    return 0;
  }


  int filter(int argc, char **argv) {
    FilterConfig c;

    // Define generic options
    boost::program_options::options_description generic("Generic options");
    generic.add_options()
      ("help,?", "show help message")
      ("filter,f", boost::program_options::value<std::string>(&c.filter)->default_value("somatic"), "Filter mode (somatic, germline)")
      ("outfile,o", boost::program_options::value<boost::filesystem::path>(&c.outfile), "Filtered SV/CNV BCF output file")
      ("minsize,m", boost::program_options::value<int32_t>(&c.minsize)->default_value(0), "min. SV/CNV size")
      ("maxsize,n", boost::program_options::value<int32_t>(&c.maxsize)->default_value(500000000), "max. SV/CNV size")
      ("quality,y", boost::program_options::value<int32_t>(&c.qualthres)->default_value(300), "min. site quality (SV)")
      ("altaf,a", boost::program_options::value<float>(&c.altaf)->default_value(0.03), "min. fractional ALT support (SV)")
      ("ratiogeno,r", boost::program_options::value<float>(&c.ratiogeno)->default_value(0.75), "min. fraction of genotyped samples (SV)")
      ("pass,p", "Filter sites for PASS")
      ("tag,t", "Tag filtered sites")
      ;

    // Define somatic options
    boost::program_options::options_description somatic("Somatic options");
    somatic.add_options()
      ("samples,s", boost::program_options::value<boost::filesystem::path>(&c.samplefile), "sample file")
      ("coverage,v", boost::program_options::value<int32_t>(&c.coverage)->default_value(10), "min. coverage in tumor (SV)")
      ("controlcont,c", boost::program_options::value<float>(&c.controlcont)->default_value(0.0), "max. frac. ALT support in control (SV)")
      ("pmiss", boost::program_options::value<float>(&c.pmiss)->default_value(0.05), "max. probability ALT missed in control (SV)")
      ("allele-diff", boost::program_options::value<int32_t>(&c.alleleDiff)->default_value(50), "min. TR length difference to any control allele (SV)")
      ("pgerm", boost::program_options::value<float>(&c.pgerm)->default_value(0.001), "probability germline (CNV)")
      ("cn-offset", boost::program_options::value<float>(&c.cn_offset)->default_value(0.5), "min. tumor-control CN offset (CNV)")
      ;

    // Define germline options
    boost::program_options::options_description germline("Germline options");
    germline.add_options()
      ("long-reads,l", boost::program_options::bool_switch(&c.longread), "long-read filter mode")
      ("rddel,e", boost::program_options::value<float>(&c.rddel)->default_value(0.8), "max. RD ratio for DEL (SV)")
      ("rddup,u", boost::program_options::value<float>(&c.rddup)->default_value(1.2), "min. RD ratio for DUP (SV)")
      ("genogq,j", boost::program_options::value<float>(&c.genogq)->default_value(10), "min. GQ for non-missing (SV)")
      ("hwe,w", boost::program_options::value<float>(&c.hwe)->default_value(0.000001), "min. HWE p-value for excess-het (0=off)")
      ("rdist", boost::program_options::value<int32_t>(&c.rdist)->default_value(250), "max. BP distance for redundant sites (SV)")
      ("rsize", boost::program_options::value<float>(&c.rsize)->default_value(0.8), "min. size ratio for redundant sites (SV)")
      ("maxsd", boost::program_options::value<float>(&c.maxsd)->default_value(0.5), "max. population copy-number SD (CNV)")
      ("cnv-mappability", boost::program_options::value<float>(&c.cnvmap)->default_value(0.3), "min. mappable and unique fraction of the CNV (germline and somatic)")
      ("cnv-max-missing", boost::program_options::value<float>(&c.cnvmaxmiss)->default_value(0.05), "max. fraction of missing GTs (CNV)")
      ("cnv-max-af", boost::program_options::value<float>(&c.cnvmaxaf)->default_value(0.7), "max. AF for DEL (CNV)")
      ("cnv-reciprocal", boost::program_options::value<float>(&c.recCnv)->default_value(0.8), "min. reciprocal overlap (CNV)")
      ("no-collapse", boost::program_options::bool_switch(&c.noCollapse), "disable redundant-site collapse")
      ("no-refine", boost::program_options::bool_switch(&c.noRefine), "disable population refinement (SV)")
      ("sex", boost::program_options::value<std::string>(&c.sexArg)->default_value("auto"), "sample sex [auto, none, file]")
      ;

    // Define hidden options
    boost::program_options::options_description hidden("Hidden options");
    hidden.add_options()
      ("input-file", boost::program_options::value<boost::filesystem::path>(&c.vcffile), "input file")
      ("rcorr", boost::program_options::value<float>(&c.rcorr)->default_value(0.8), "min. genotype R^2 for redundant sites")
      ("rminshared", boost::program_options::value<int32_t>(&c.rminshared)->default_value(20), "min. samples to assess GT concordance")
      ("genogq-multi", boost::program_options::value<float>(&c.genogqMulti)->default_value(3), "min. GQ for non-missing at multi-allelic loci")
      ("multi-alt-reads", boost::program_options::value<int32_t>(&c.multiAltReads)->default_value(8), "min. ALT reads for multi-allelic loci")
      ("multi-alt-frac", boost::program_options::value<float>(&c.multiAltFrac)->default_value(0.35, "0.35"), "min. ALT read fraction for multi-allelic loci")
      ;
    boost::program_options::positional_options_description pos_args;
    pos_args.add("input-file", -1);

    // Set the visibility
    boost::program_options::options_description cmdline_options;
    cmdline_options.add(generic).add(somatic).add(germline).add(hidden);
    boost::program_options::options_description visible_options;
    visible_options.add(generic).add(somatic).add(germline);
    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).positional(pos_args).run(), vm);
    boost::program_options::notify(vm);
    

    // Check command line arguments
    if ((vm.count("help")) || (!vm.count("input-file"))) {
      std::cerr << std::endl;
      std::cerr << "Usage: delly " << argv[0] << " [OPTIONS] <input.bcf>" << std::endl;
      std::cerr << visible_options << "\n";
      return 0;
    }

    // Filter for PASS
    if (vm.count("pass")) c.filterForPass = true;
    else c.filterForPass = false;
    
    // Soft filtering
    if (vm.count("tag")) c.softFilter = true;
    else c.softFilter = false;
    
    // Population Genomics
    if (c.filter == "germline") c.controlcont = 1.0;

    // For long reads split-reads genotype small DELs and DUPs
    if (c.longread) c.rdMinSize = 500;
    else c.rdMinSize = 0;
    
    // EM parameters for population refinement
    c.epsilon = 1e-20;
    c.maxiter = 1000;
    
    // Check sample file
    std::set<std::string> tSet;
    std::set<std::string> cSet;
    if (c.filter == "somatic") {
      c.hasSampleFile = true;
      if (!(boost::filesystem::exists(c.samplefile) && boost::filesystem::is_regular_file(c.samplefile) && boost::filesystem::file_size(c.samplefile))) {
	std::cerr << "Sample file is missing " << c.samplefile.string() << std::endl;
	return 1;
      } else {
	// Get samples
	std::ifstream sampleFile(c.samplefile.string().c_str(), std::ifstream::in);
	if (sampleFile.is_open()) {
	  while (sampleFile.good()) {
	    std::string sampleFromFile;
	    getline(sampleFile, sampleFromFile);
	    typedef boost::tokenizer< boost::char_separator<char> > Tokenizer;
	    boost::char_separator<char> sep(",\t ");
	    Tokenizer tokens(sampleFromFile, sep);
	    Tokenizer::iterator tokIter = tokens.begin();
	    if (tokIter != tokens.end()) {
	      std::string sample = *tokIter++;
	      if (tokIter != tokens.end()) {
		std::string type = *tokIter;
		if (type == "control") cSet.insert(sample);
		else if (type == "tumor") tSet.insert(sample);
		else {
		  std::cerr << "Sample type for " << sample << " is neither tumor nor control" << std::endl;
		  return 1;
		}
	      }
	    }
	  }
	  sampleFile.close();
	}
	if (tSet.empty()) {
	  std::cerr << "No tumor samples specified." << std::endl;
	  return 1;
	}
	if (cSet.empty()) {
	  std::cerr << "No control samples specified." << std::endl;
	  return 1;
	}
	std::vector<std::string> intersection;
	std::set_intersection(cSet.begin(), cSet.end(), tSet.begin(), tSet.end(), std::back_inserter(intersection));
	if (!intersection.empty()) {
	  std::cerr << "Sample " << intersection[0] << " is both a tumor and control sample." << std::endl;
	  return 1;
	}
      }
    } else c.hasSampleFile = false;
    
    // Check input VCF file
    if (vm.count("input-file")) {
      if (!(boost::filesystem::exists(c.vcffile) && boost::filesystem::is_regular_file(c.vcffile) && boost::filesystem::file_size(c.vcffile))) {
	std::cerr << "Input VCF/BCF file is missing: " << c.vcffile.string() << std::endl;
	return 1;
      }
      htsFile* ifile = bcf_open(c.vcffile.string().c_str(), "r");
      if (ifile == NULL) {
	std::cerr << "Fail to open file " << c.vcffile.string() << std::endl;
	return 1;
      }
      hts_idx_t* bcfidx = NULL;
      tbx_t* tbx = NULL;
      if (hts_get_format(ifile)->format==vcf) tbx = tbx_index_load(c.vcffile.string().c_str());
      else bcfidx = bcf_index_load(c.vcffile.string().c_str());
      if ((bcfidx == NULL) && (tbx == NULL)) {
	std::cerr << "Fail to open index file for " << c.vcffile.string() << std::endl;
	return 1;
      }
      bcf_hdr_t* hdr = bcf_hdr_read(ifile);
      if (hdr == NULL) {
	std::cerr << "Fail to header for " << c.vcffile.string() << std::endl;
	return 1;
      }
      if (!(bcf_hdr_nsamples(hdr)>0)) {
	std::cerr << "BCF/VCF file has no sample genotypes!" << std::endl;
	return 1;
      }
      // Check sample names
      if (c.filter == "somatic") {
	for (int i = 0; i < bcf_hdr_nsamples(hdr); ++i) {
	  if (tSet.find(hdr->samples[i]) != tSet.end()) c.tumorSet.insert(hdr->samples[i]);
	  else if (cSet.find(hdr->samples[i]) != cSet.end()) c.controlSet.insert(hdr->samples[i]);
	  else std::cerr << "Warning: Sample " << hdr->samples[i] << " is missing in sample file." << std::endl;
	}
	if (c.tumorSet.empty()) {
	  std::cerr << "No tumor samples specified." << std::endl;
	  return 1;
	}
	if (c.controlSet.empty()) {
	  std::cerr << "No control samples specified." << std::endl;
	  return 1;
	}
      }
      bcf_hdr_destroy(hdr);
      if (bcfidx) hts_idx_destroy(bcfidx);
      if (tbx) tbx_destroy(tbx);
      bcf_close(ifile);
    }

    // Check outfile
    if (!vm.count("outfile")) c.outfile = "-";
    else {
      if (c.outfile.string() != "-") {
	if (!_outfileValid(c.outfile)) return 1;
      }
    }
    
    // Show cmd
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    std::cerr << '[' << boost::posix_time::to_simple_string(now) << "] ";
    std::cerr << "delly ";
    for(int i=0; i<argc; ++i) { std::cerr << argv[i] << ' '; }
    std::cerr << std::endl;

    return filterRun(c);
  }
  
}

#endif
