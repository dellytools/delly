#ifndef CNV_H
#define CNV_H

#include <limits>
#include <iomanip>
#include "baf.h"
#include <algorithm>
#include <fstream>

#include <boost/filesystem.hpp>
#include <boost/multi_array.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/unordered_map.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/tokenizer.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/hypergeometric.hpp>
#include <boost/iostreams/filtering_streambuf.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filter/zlib.hpp>
#include <boost/accumulators/accumulators.hpp>
#include <boost/accumulators/statistics.hpp>

#include <htslib/faidx.h>
#include <htslib/vcf.h>
#include <htslib/sam.h>
#include "util.h"
#include "ploidy.h"


namespace torali
{

  struct SVBreakpoint {
    int32_t pos;
    int32_t cilow;
    int32_t cihigh;
    int32_t qual;
    int32_t support;
    bool sv;

    explicit SVBreakpoint(int32_t const p) : pos(p), cilow(0), cihigh(0), qual(0), support(0), sv(false) {}
    SVBreakpoint(int32_t const p, int32_t const cil, int32_t const cih, int32_t q, int32_t const sup) : pos(p), cilow(cil), cihigh(cih), qual(q), support(sup), sv(false) {}
    SVBreakpoint(int32_t const p, int32_t const cil, int32_t const cih, int32_t q, int32_t const sup, bool const s) : pos(p), cilow(cil), cihigh(cih), qual(q), support(sup), sv(s) {}

    bool operator<(const SVBreakpoint& sv2) const {
      return ((pos<sv2.pos) || ((pos==sv2.pos) && (qual<sv2.qual)));
    }
  };

  // Segment boundary
  struct CnvBoundary {
    int32_t w;
    int32_t bp;
    int32_t sr;

    CnvBoundary(int32_t const w_, int32_t const bp_, int32_t const sr_) : w(w_), bp(bp_), sr(sr_) {}

    bool operator<(const CnvBoundary& o) const {
      return ((w < o.w) || ((w == o.w) && (sr > o.sr)));
    }
  };

  // Run of homozygosity
  struct RohRun {
    std::string chr;
    int32_t start;
    int32_t end;
    uint32_t sites;
    uint32_t het;
    double cn;
    std::string label;

    RohRun(std::string const& c, int32_t const s, int32_t const e, uint32_t const ns, uint32_t const nh, double const icn, std::string const& l) : chr(c), start(s), end(e), sites(ns), het(nh), cn(icn), label(l) {}
  };

  // Deletion or tandem duplication of an SV call set
  struct SvInterval {
    int32_t start;
    int32_t end;
    int32_t support;
    bool dup;

    SvInterval(int32_t const s, int32_t const e, int32_t const sup, bool const d) : start(s), end(e), support(sup), dup(d) {}

    bool operator<(const SvInterval& o) const {
      return ((start < o.start) || ((start == o.start) && (end < o.end)));
    }
  };

  // Depth track
  struct DepthTrack {
    bool gated;
    bool totalGc;
  };

  inline DepthTrack uniqueTrack() {
    DepthTrack dt;
    dt.gated = true;
    dt.totalGc = false;
    return dt;
  }

  inline DepthTrack totalTrack() {
    DepthTrack dt;
    dt.gated = false;
    dt.totalGc = true;
    return dt;
  }

  template<typename TConfig>
  inline bool
  _posUsed(DepthTrack const& dt, TConfig const& c, std::vector<uint16_t> const& gcContent, std::vector<uint16_t> const& uniqContent, std::pair<uint32_t, uint32_t> const& gcbound, int32_t const pos) {
    if (!((gcContent[pos] > gcbound.first) && (gcContent[pos] < gcbound.second))) return false;
    return (!dt.gated) || (uniqContent[pos] >= c.fragmentUnique * c.meanisize);
  }
  
  template<typename TGcBias>
  inline double
  _expCov(DepthTrack const& dt, TGcBias const& gcbias, uint16_t const gc) {
    return dt.totalGc ? gcbias[gc].coverageTotal : gcbias[gc].coverage;
  }

  // Sex chromosomes (1 for autosomes, 0.5 for haploid, 0 for chrY in a female)
  template<typename TConfig>
  inline double
  _chrFactor(TConfig const& c, int32_t const tid, int32_t const pos) {
    typename std::map<int32_t, int32_t>::const_iterator it = c.chrSexCN.find(tid);
    if (it == c.chrSexCN.end()) return 1.0;
    if ((it->second == 1) && (tid == c.parTid) && (_inRegions(c.parX, pos))) return 1.0;
    return (double) it->second / 2.0;
  }

  template<typename TConfig>
  inline double
  _ctrlPloidyChr(TConfig const& c, int32_t const tid, int32_t const pos) {
    return c.ctrlPloidy * _chrFactor(c, tid, pos);
  }

  // Reference CN
  template<typename TConfig>
  inline int32_t
  _refCN(TConfig const& c, int32_t const tid, int32_t const pos) {
    double const pl = (c.somatic) ? c.ctrlPloidy : c.ploidy;
    return boost::math::iround(pl * _chrFactor(c, tid, pos));
  }

  inline int32_t
  _cnvMid(CNV const& cnv) {
    return (int32_t) (((int64_t) cnv.start + (int64_t) cnv.end) / 2);
  }

  template<typename TConfig>
  inline double
  _ratioToCN(TConfig const& c, double const r, int32_t const tid, int32_t const pos) {
    if (c.somatic) return (c.expectedCN * r - _ctrlPloidyChr(c, tid, pos) * (1.0 - c.purity)) / c.purity;
    return (double) c.ploidy * r;
  }

  // Read-depth copy number
  template<typename TConfig, typename TGcBias, typename TCoverage>
  inline double
  _segmentCN(TConfig const& c, DepthTrack const& dt, std::pair<uint32_t, uint32_t> const& gcbound, std::vector<uint16_t> const& gcContent, std::vector<uint16_t> const& uniqContent, TGcBias const& gcbias, std::vector<float> const& tileFac, uint32_t const regWin, TCoverage const& cov, int32_t const tid, int32_t const start, int32_t const end, int32_t const reflen) {
    double covsum = 0, expcov = 0;
    for(int32_t p = start; (p < end) && (p < reflen); ++p) {
      if (_posUsed(dt, c, gcContent, uniqContent, gcbound, p)) {
	covsum += cov[p];
	expcov += _expCov(dt, gcbias, gcContent[p]) * (tileFac.empty() ? 1.0 : (double) tileFac[p / regWin]);
      }
    }
    return (expcov > 0) ? _ratioToCN(c, covsum / expcov, tid, (int32_t) (((int64_t) start + (int64_t) end) / 2)) : (double) c.ploidy;
  }

  // Robust CN shift at a breakpoint
  template<typename TConfig, typename TGcBias, typename TCoverage>
  inline bool
  _robustShift(TConfig const& c, DepthTrack const& dt, std::pair<uint32_t, uint32_t> const& gcbound, std::vector<uint16_t> const& gcContent, std::vector<uint16_t> const& uniqContent, TGcBias const& gcbias, TCoverage const& cov, int32_t const refIndex, int32_t const lo, int32_t const hi, int32_t const bppos) {
    double const flankExpTarget = (c.targetExpCov > 0) ? c.targetExpCov : 1000.0;
    int32_t const maxFlank = 1000000;
    double const minCnShift = 0.5;
    double const rFloor = 1.0 / 64.0;
    double const subExp = flankExpTarget / 8.0;
    std::vector<double> zl;
    std::vector<double> zr;
    {
      double covsum = 0, expcov = 0;
      int32_t span = 0;
      for(int32_t pos = bppos - 1; (pos >= lo) && (span < maxFlank) && (zl.size() < 8); --pos, ++span) {
	if (_posUsed(dt, c, gcContent, uniqContent, gcbound, pos)) {
	  covsum += cov[pos];
	  expcov += _expCov(dt, gcbias, gcContent[pos]);
	  if (expcov >= subExp) {
	    zl.push_back(std::log2(std::max(covsum / expcov, rFloor)));
	    covsum = 0;
	    expcov = 0;
	  }
	}
      }
    }
    {
      double covsum = 0, expcov = 0;
      int32_t span = 0;
      for(int32_t pos = bppos; (pos < hi) && (span < maxFlank) && (zr.size() < 8); ++pos, ++span) {
	if (_posUsed(dt, c, gcContent, uniqContent, gcbound, pos)) {
	  covsum += cov[pos];
	  expcov += _expCov(dt, gcbias, gcContent[pos]);
	  if (expcov >= subExp) {
	    zr.push_back(std::log2(std::max(covsum / expcov, rFloor)));
	    covsum = 0;
	    expcov = 0;
	  }
	}
      }
    }
    if ((zl.size() < 2) || (zr.size() < 2)) return false;
    double mL = 0, mR = 0;
    for(uint32_t k = 0; k < zl.size(); ++k) mL += zl[k];
    mL /= (double) zl.size();
    for(uint32_t k = 0; k < zr.size(); ++k) mR += zr[k];
    mR /= (double) zr.size();
    double ss = 0;
    for(uint32_t k = 0; k < zl.size(); ++k) ss += (zl[k] - mL) * (zl[k] - mL);
    for(uint32_t k = 0; k < zr.size(); ++k) ss += (zr[k] - mR) * (zr[k] - mR);
    double const sd = std::sqrt(ss / (double) (zl.size() + zr.size() - 2));
    double const se = sd * std::sqrt(1.0 / (double) zl.size() + 1.0 / (double) zr.size());
    double const cnL = _ratioToCN(c, std::exp2(mL), refIndex, bppos);
    double const cnR = _ratioToCN(c, std::exp2(mR), refIndex, bppos);
    return ((std::abs(cnL - cnR) >= minCnShift) && (std::abs(mR - mL) >= 3.0 * se));
  }

  // Collect candidate CNV boundaries
  template<typename TConfig, typename TGcBias, typename TCoverage>
  inline void
  collectBreakpoints(TConfig const& c, std::pair<uint32_t, uint32_t> const& gcbound, std::vector<uint16_t> const& gcContent, std::vector<uint16_t> const& uniqContent, TGcBias const& gcbias, TCoverage const& cov, bam_hdr_t const* hdr, int32_t const refIndex, std::vector<int32_t>& clips, std::vector<SVBreakpoint>& chrbp) {
    DepthTrack const dt = uniqueTrack();
    if (clips.empty()) return;
    std::sort(clips.begin(), clips.end());
    int32_t const bpTol = (int32_t) (2 * c.minClip);
    int32_t const reflen = (int32_t) hdr->target_len[refIndex];
    uint32_t i = 0;
    while (i < clips.size()) {
      // Cluster split-reads
      uint32_t j = i;
      int64_t possum = clips[i];
      uint32_t support = 1;
      while ((j + 1 < clips.size()) && (clips[j+1] - clips[j] <= bpTol)) {
	++j;
	possum += clips[j];
	++support;
      }
      if (support >= c.minBpSupport) {
	int32_t const bppos = (int32_t) (possum / support);
	if (_robustShift(c, dt, gcbound, gcContent, uniqContent, gcbias, cov, refIndex, 0, reflen, bppos)) {
	  int32_t const qual = 50 + (int32_t) std::min(support, (uint32_t) 40);
	  chrbp.push_back(SVBreakpoint(bppos, -bpTol, bpTol, qual, (int32_t) support));
	}
      }
      i = j + 1;
    }
    std::sort(chrbp.begin(), chrbp.end());
  }


  // Reference low-complexity
  inline double
  _lowComplexFrac(char const* ref, int32_t const start, int32_t const end) {
    int32_t const tile = 500;
    double const entCut = 1.8;
    int32_t nt = 0, lc = 0;
    for(int32_t p = start; (p + tile <= end); p += tile) {
      std::string s(ref + p, ref + p + tile);
      for(uint32_t i = 0; i < s.size(); ++i) s[i] = toupper(s[i]);
      if (entropy(s) < entCut) ++lc;
      ++nt;
    }
    return (nt > 0) ? ((double) lc / (double) nt) : 0.0;
  }

  template<typename TConfig, typename TGcBias, typename TCoverage>
  inline void
  genotypeCNVs(TConfig const& c, std::pair<uint32_t, uint32_t> const& gcbound, std::vector<uint16_t> const& gcContent, std::vector<uint16_t> const& uniqContent, TGcBias const& gcbias, std::vector<float> const& tileFac, uint32_t const regWin, TCoverage const& cov, TCoverage const& covUniq, TCoverage const& covMap, TCoverage const& covAll, char const* ref, bam_hdr_t const* hdr, int32_t const refIndex, std::vector<CNV>& cnvs) {
    for(uint32_t n = 0; n < cnvs.size(); ++n) {
      if (cnvs[n].chr != refIndex) continue;
      if (ref != NULL) cnvs[n].refbase = _refAnchor(ref, cnvs[n].start + 1, hdr->target_len[refIndex])[0];
      DepthTrack const dt = uniqueTrack();
      double covsum = 0;
      double expcov = 0;
      int32_t winlen = 0;
      int32_t pos = cnvs[n].start;
      while((pos < cnvs[n].end) && (pos < (int32_t) hdr->target_len[refIndex])) {
	if (_posUsed(dt, c, gcContent, uniqContent, gcbound, pos)) {
	  covsum += cov[pos];
	  expcov += _expCov(dt, gcbias, gcContent[pos]) * (tileFac.empty() ? 1.0 : (double) tileFac[pos / regWin]);
	  ++winlen;
	}
	++pos;
      }
      double cn = c.ploidy;
      if (expcov > 0) cn = _ratioToCN(c, covsum / expcov, refIndex, _cnvMid(cnvs[n]));
      double mp = (double) winlen / (double) (cnvs[n].end - cnvs[n].start);
      cnvs[n].cn = cn;
      cnvs[n].mappable = mp;

      // Double track CN
      int32_t const reflenL = (int32_t) hdr->target_len[refIndex];
      cnvs[n].rdcnu = _segmentCN(c, uniqueTrack(), gcbound, gcContent, uniqContent, gcbias, tileFac, regWin, cov, refIndex, cnvs[n].start, cnvs[n].end, reflenL);
      cnvs[n].rdcnt = _segmentCN(c, totalTrack(), gcbound, gcContent, uniqContent, gcbias, tileFac, regWin, covAll, refIndex, cnvs[n].start, cnvs[n].end, reflenL);

      // Uniquely-mappable
      double ufrac = -1;
      double ucov = 0;
      double tcov = 0;
      for(int32_t p = cnvs[n].start; (p < cnvs[n].end) && (p < (int32_t) hdr->target_len[refIndex]); ++p) {
	ucov += covUniq[p];
	tcov += covMap[p];
      }
      if (tcov > 0) ufrac = ucov / tcov;
      cnvs[n].uniqfrac = ufrac;

      // Reference low-complexity fraction of the CNV span
      cnvs[n].lowcomplex = _lowComplexFrac(ref, cnvs[n].start, std::min(cnvs[n].end, (int32_t) hdr->target_len[refIndex]));

      // Estimate SD
      boost::accumulators::accumulator_set<double, boost::accumulators::features<boost::accumulators::tag::mean, boost::accumulators::tag::variance> > acc;
      uint32_t wsz = winlen / 10;
      if (wsz > 1) {
	covsum = 0;
	expcov = 0;
	winlen = 0;
	pos = cnvs[n].start;
	while((pos < cnvs[n].end) && (pos < (int32_t) hdr->target_len[refIndex])) {
	  if (_posUsed(dt, c, gcContent, uniqContent, gcbound, pos)) {
	    covsum += cov[pos];
	    expcov += _expCov(dt, gcbias, gcContent[pos]) * (tileFac.empty() ? 1.0 : (double) tileFac[pos / regWin]);
	    ++winlen;
	    if (winlen % wsz == 0) {
	      double cn = c.ploidy;
	      if (expcov > 0) cn = _ratioToCN(c, covsum / expcov, refIndex, _cnvMid(cnvs[n]));
	      acc(cn);
	      covsum = 0;
	      expcov = 0;
	    }
	  }
	  ++pos;
	}
	cnvs[n].sd = sqrt(boost::accumulators::variance(acc));
	if (cnvs[n].sd < 0.025) cnvs[n].sd = 0.025;
      } else {
	// Invalid
	cnvs[n].cn = -1;
	cnvs[n].sd = 0.025;
      }
    }
  }
  
  // Merge segments
  inline void
  mergeAdjacentSameCN(std::vector<CNV>& cnvs, double const mergeTol, double const cnTol) {
    if (cnvs.empty()) return;
    std::vector<CNV> out;
    out.push_back(cnvs[0]);
    for(uint32_t i = 1; i < cnvs.size(); ++i) {
      CNV& prev = out.back();
      CNV const& cur = cnvs[i];
      // Same CN?
      bool sameCN = false;
      if ((prev.cn >= 0) && (cur.cn >= 0)) {
	double zl = std::log2(std::max(prev.cn, 0.03));
	double zr = std::log2(std::max(cur.cn, 0.03));
	sameCN = ((std::abs(zl - zr) < mergeTol) || (std::abs(prev.cn - cur.cn) < cnTol));
      }
      if ((prev.srright > 0) || (cur.srleft > 0)) sameCN = false;
      if ((sameCN) && (prev.cnmajor >= 0) && (cur.cnmajor >= 0) && ((prev.cnmajor != cur.cnmajor) || (prev.cnminor != cur.cnminor))) sameCN = false;
      if (sameCN && (prev.chr == cur.chr) && (cur.start <= prev.end)) {
	double w1 = (double) (prev.end - prev.start);
	double w2 = (double) (cur.end - cur.start);
	double wsum = (w1 + w2 > 0) ? (w1 + w2) : 1.0;
	prev.cn = (prev.cn * w1 + cur.cn * w2) / wsum;
	prev.mappable = (prev.mappable * w1 + cur.mappable * w2) / wsum;
	prev.sd = (prev.sd * w1 + cur.sd * w2) / wsum;
	prev.ciendlow = cur.ciendlow;
	prev.ciendhigh = cur.ciendhigh;
	prev.end = cur.end;
	prev.srright = cur.srright;
	if ((prev.nsites >= 0) && (cur.nsites >= 0)) {
	  int32_t const nh = prev.nhet + cur.nhet;
	  if ((prev.baf >= 0) && (cur.baf >= 0) && (nh > 0)) prev.baf = (prev.baf * prev.nhet + cur.baf * cur.nhet) / (double) nh;
	  else if (cur.baf >= 0) prev.baf = cur.baf;
	  prev.nhet = nh;
	  if ((prev.nhetc >= 0) && (cur.nhetc >= 0)) prev.nhetc += cur.nhetc;
	  else prev.nhetc = -1;
	  prev.nsites += cur.nsites;
	}
      } else out.push_back(cur);
    }
    cnvs.swap(out);
  }

  // Allele-specific CN
  template<typename TConfig>
  inline void
  _alleleCN(TConfig const& c, int32_t const tid, int32_t const pos, double const cn, double const baf, int32_t& cnmajor, int32_t& cnminor) {
    cnmajor = -1;
    cnminor = -1;
    if (cn < 0) return;
    int32_t const n = boost::math::iround(cn);
    if ((baf < 0) && (n > 1)) return;
    if (n <= 1) {
      // CN0 and CN1 are trivially allele-specific
      cnmajor = n;
      cnminor = 0;
      return;
    }
    // Observed BAF
    double const dev2 = (0.5 - baf) * (0.5 - baf) - (0.5 - c.bafBal) * (0.5 - c.bafBal);
    double const bafTrue = (dev2 > 0) ? (0.5 - std::sqrt(dev2)) : 0.5;
    double bEst = 0;
    if (c.somatic) {
      double const ctrlPl = _ctrlPloidyChr(c, tid, pos);
      double const total = c.purity * cn + (1.0 - c.purity) * ctrlPl;
      bEst = (bafTrue * total - 0.5 * ctrlPl * (1.0 - c.purity)) / c.purity;
    } else bEst = bafTrue * cn;
    int32_t nB = boost::math::iround(bEst);
    if (nB < 0) nB = 0;
    if (nB > n / 2) nB = n / 2;
    cnminor = nB;
    cnmajor = n - nB;
  }

  // Expected BAF
  template<typename TConfig>
  inline double
  _bafExpected(TConfig const& c, int32_t const tid, int32_t const pos, int32_t const n, int32_t const nB) {
    double bafTrue = 0.5;
    if (n <= 0) return -1;   // no tumour copies: the het. sites of the normal contamination carry no information on the tumour state
    if (c.somatic) {
      double const ctrlPl = _ctrlPloidyChr(c, tid, pos);
      double const total = c.purity * n + (1.0 - c.purity) * ctrlPl;
      if (total <= 1e-6) return -1;
      bafTrue = (c.purity * nB + 0.5 * ctrlPl * (1.0 - c.purity)) / total;
    } else bafTrue = (double) nB / (double) n;
    double const obs = 0.5 - std::sqrt((0.5 - bafTrue) * (0.5 - bafTrue) + (0.5 - c.bafBal) * (0.5 - c.bafBal));
    return std::max(obs, 0.0);
  }

  // CNL from read-depth
  template<typename TConfig>
  inline int32_t
  _computeCNLsBaf(TConfig const& c, CNV const& cnv, float* gl, int32_t* gqval, int32_t const refcn) {
    int32_t const qval = _computeCNLs(c, cnv.cn, cnv.sd, gl, gqval, 0, refcn);
    if ((cnv.baf < 0) || (cnv.cn < 0)) return qval;
    double const minMapGermline = 0.8;
    if ((!c.somatic) && (cnv.mappable < minMapGermline)) return qval;
    double const sdStat = 0.15 / std::sqrt((double) std::max(cnv.nhet, 20));
    double const sdBaf = std::max((double) c.bafSdMin, sdStat);
    double const log10e = 1.0 / std::log(10.0);
    double const zCap = (cnv.mappable >= minMapGermline) ? (3.0 * sdBaf / sdStat) : 3.0;
    double const llCap = -0.5 * zCap * zCap * log10e;
    bool const hetTerm = ((!c.somatic) && (c.rohHet > 0) && (cnv.nsites >= 30) && (cnv.nhetc >= 0));
    double llHet[2] = {0, 0};
    if (hetTerm) {
      double const hetCap = 10.0;
      double const pHet = std::min(std::max((double) c.rohHet, 0.02), 0.9);
      double const pLoh = std::max(0.01, 0.1 * pHet);
      double const nh = (double) std::min(cnv.nhetc, cnv.nsites);
      double const nn = (double) cnv.nsites - nh;
      llHet[0] = nh * std::log(pLoh) + nn * std::log(1.0 - pLoh);
      llHet[1] = nh * std::log(pHet) + nn * std::log(1.0 - pHet);
      double const mx = std::max(llHet[0], llHet[1]);
      llHet[0] = std::max(llHet[0] - mx, -hetCap) * log10e;
      llHet[1] = std::max(llHet[1] - mx, -hetCap) * log10e;
    }
    for(int32_t n = 0; n < (int32_t) MAX_CN; ++n) {
      double best = llCap;
      for(int32_t nB = 0; nB <= n / 2; ++nB) {
	double const e = _bafExpected(c, cnv.chr, _cnvMid(cnv), n, nB);
	if (e < 0) continue;
	double const z = std::min(zCap, std::abs(cnv.baf - e) / sdBaf);
	double ll = -0.5 * z * z * log10e;
	if (hetTerm) ll += llHet[(nB == 0) ? 0 : 1];
	if (ll > best) best = ll;
      }
      gl[n] += best;
      if (gl[n] < SMALLEST_GL) gl[n] = SMALLEST_GL;
    }
    int32_t lo = std::max(0, std::min((int32_t) MAX_CN - 1, (int32_t) std::floor(cnv.cn)));
    int32_t hi = std::max(0, std::min((int32_t) MAX_CN - 1, (int32_t) std::ceil(cnv.cn)));
    if (!c.somatic) {
      int32_t const rd = std::max(0, std::min((int32_t) MAX_CN - 1, boost::math::iround(cnv.cn)));
      int32_t const toward = (rd > refcn) ? (rd - 1) : ((rd < refcn) ? (rd + 1) : rd);
      lo = std::min(rd, toward);
      hi = std::max(rd, toward);
    }
    double const adjMin = std::min(gl[lo], gl[hi]) - 0.1;
    for(int32_t n = 0; n < (int32_t) MAX_CN; ++n) {
      if ((n != lo) && (n != hi) && (gl[n] > adjMin)) gl[n] = (float) std::max(adjMin, (double) SMALLEST_GL);
    }
    int32_t glBest = 0;
    int32_t glBest2nd = 1;
    if (gl[glBest] < gl[glBest2nd]) { glBest = 1; glBest2nd = 0; }
    for(int32_t n = 2; n < (int32_t) MAX_CN; ++n) {
      if (gl[n] > gl[glBest2nd]) {
	if (gl[n] > gl[glBest]) { glBest2nd = glBest; glBest = n; }
	else glBest2nd = n;
      }
    }
    uint32_t const plBest = (uint32_t) boost::math::round(-10 * gl[glBest]);
    uint32_t const plBest2nd = (uint32_t) boost::math::round(-10 * gl[glBest2nd]);
    gqval[0] = plBest2nd - plBest;
    double const glBestVal = gl[glBest];
    for(int32_t n = 0; n < (int32_t) MAX_CN; ++n) gl[n] -= glBestVal;
    return qval;
  }

  // BAF quality
  template<typename TConfig>
  inline int32_t
  _bafQual(TConfig const& c, CNV const& cnv, int32_t const refcn) {
    if ((cnv.baf < 0) || (cnv.cnmajor < 0)) return 0;
    double const eBal = _bafExpected(c, cnv.chr, _cnvMid(cnv), refcn, refcn / 2);
    double const eBest = _bafExpected(c, cnv.chr, _cnvMid(cnv), cnv.cnmajor + cnv.cnminor, cnv.cnminor);
    if ((eBal < 0) || (eBest < 0)) return 0;
    double const sdBaf = std::max((double) c.bafSdMin, 0.15 / std::sqrt((double) std::max(cnv.nhet, 20)));
    double const q = 10.0 * 0.5 * ((cnv.baf - eBal) * (cnv.baf - eBal) - (cnv.baf - eBest) * (cnv.baf - eBest)) / (sdBaf * sdBaf) / std::log(10.0);
    return (q > 0) ? (int32_t) q : 0;
  }

  // Integer CN of a segment
  template<typename TConfig>
  inline int32_t
  _jointCN(TConfig const& c, CNV const& cnv) {
    if (cnv.cn < 0) return -1;
    int32_t const rd = boost::math::iround(cnv.cn);
    if (rd >= (int32_t) MAX_CN) return rd;
    float gl[MAX_CN];
    int32_t gq[1];
    _computeCNLsBaf(c, cnv, gl, gq, _refCN(c, cnv.chr, _cnvMid(cnv)));
    int32_t best = 0;
    for(int32_t n = 1; n < (int32_t) MAX_CN; ++n) if (gl[n] > gl[best]) best = n;
    return best;
  }

  // Integer (allele-specific) CN
  template<typename TConfig>
  inline void
  _integerCN(TConfig const& c, CNV& cnv) {
    uint32_t const minSites = 30;
    double const lohFrac = 0.25;
    if ((c.bafTypicalHet >= 0.5) && (cnv.nsites >= (int32_t) minSites) && ((double) cnv.nhet / (double) cnv.nsites < lohFrac * c.bafTypicalHet)) cnv.baf = 0;
    cnv.cnint = (cnv.baf >= 0) ? _jointCN(c, cnv) : -1;
    _alleleCN(c, cnv.chr, _cnvMid(cnv), (cnv.cnint >= 0) ? (double) cnv.cnint : cnv.cn, cnv.baf, cnv.cnmajor, cnv.cnminor);
  }

  // BAF annotation
  template<typename TConfig>
  inline void
  annotateBaf(TConfig const& c, std::vector<AlleleCount> const& snvChr, BafModel const& bm, int32_t const refIndex, std::vector<CNV>& cnvs) {
    uint32_t const minHet = 20;
    for(uint32_t n = 0; n < cnvs.size(); ++n) {
      if (cnvs[n].chr != refIndex) continue;
      double ll = 0;
      BinBaf bb = binBaf(snvChr, cnvs[n].start, cnvs[n].end, minHet, bm, ll);
      cnvs[n].nsites = (int32_t) bb.nsites;
      cnvs[n].nhet = (int32_t) bb.nhet;
      cnvs[n].nhetc = (int32_t) bb.nhetc;
      cnvs[n].baf = bb.baf;
      _integerCN(c, cnvs[n]);
    }
  }

  // Runs of homozygosity
  template<typename TConfig>
  inline void
  rohRegions(TConfig const& c, std::vector<AlleleCount> const& snvChr, bam_hdr_t const* hdr, int32_t const refIndex, std::vector<CNV> const& cnvs, std::vector<RohRun>& runs) {
    uint32_t const minSites = 50;
    uint32_t const n = snvChr.size();
    if ((c.rohHet <= 0) || (n < minSites)) return;
    if (_chrFactor(c, refIndex, (int32_t) (hdr->target_len[refIndex] / 2)) != 1.0) return;
    double const rohFloor = 0.005;
    double const pHet = std::min(std::max((double) c.rohHet, 0.02), 0.9);
    double const pRoh = std::min(rohFloor, 0.5 * pHet);
    double const lHet[2] = {std::log(pRoh), std::log(pHet)};
    double const lHom[2] = {std::log(1.0 - pRoh), std::log(1.0 - pHet)};
    std::vector<uint8_t> het(n, 0);
    for(uint32_t i = 0; i < n; ++i) het[i] = (_confidentHet(snvChr[i])) ? 1 : 0;
    // Viterbi (state 0: ROH, state 1: heterozygous)
    std::vector<uint8_t> bt0(n, 0);
    std::vector<uint8_t> bt1(n, 1);
    double v0 = std::log(0.1) + (het[0] ? lHet[0] : lHom[0]);
    double v1 = std::log(0.9) + (het[0] ? lHet[1] : lHom[1]);
    for(uint32_t i = 1; i < n; ++i) {
      double const dist = (double) (snvChr[i].pos - snvChr[i-1].pos);
      double const pSwitch = std::min(0.5, 1e-4 + 1e-8 * dist);
      double const lStay = std::log(1.0 - pSwitch);
      double const lSwitch = std::log(pSwitch);
      double const s0 = v0 + lStay, s0b = v1 + lSwitch;
      double const s1 = v1 + lStay, s1b = v0 + lSwitch;
      bt0[i] = (s0 >= s0b) ? 0 : 1;
      bt1[i] = (s1 >= s1b) ? 1 : 0;
      double const nv0 = std::max(s0, s0b) + (het[i] ? lHet[0] : lHom[0]);
      double const nv1 = std::max(s1, s1b) + (het[i] ? lHet[1] : lHom[1]);
      v0 = nv0;
      v1 = nv1;
    }
    std::vector<uint8_t> state(n, 1);
    uint8_t st = (v0 > v1) ? 0 : 1;
    for(int32_t i = (int32_t) n - 1; i >= 0; --i) {
      state[i] = st;
      if (i > 0) st = (st == 0) ? bt0[i] : bt1[i];
    }
    // Runs
    uint32_t i = 0;
    while (i < n) {
      if (state[i] != 0) { ++i; continue; }
      uint32_t j = i;
      while ((j + 1 < n) && (state[j+1] == 0)) ++j;
      int32_t const rs = snvChr[i].pos;
      int32_t const re = snvChr[j].pos + 1;
      bool const dense = ((double) (j - i + 1) / (double) (re - rs) >= 0.2 * (double) n / (double) hdr->target_len[refIndex]);
      int32_t const candLen = std::min((int32_t) c.rohMinLen, 500000);
      if ((re - rs >= candLen) && (j - i + 1 >= minSites) && (dense)) {
	uint32_t nh = 0;
	for(uint32_t k = i; k <= j; ++k) nh += het[k];
	double cnsum = 0, wsum = 0;
	for(uint32_t k = 0; k < cnvs.size(); ++k) {
	  if ((cnvs[k].chr != refIndex) || (cnvs[k].svcand) || (cnvs[k].cn < 0)) continue;
	  int32_t const o = std::min(cnvs[k].end, re) - std::max(cnvs[k].start, rs);
	  if (o > 0) { cnsum += cnvs[k].cn * (double) o; wsum += (double) o; }
	}
	double const cn = (wsum > 0) ? (cnsum / wsum) : -1.0;
	int32_t const refcn = _refCN(c, refIndex, (int32_t) (((int64_t) rs + (int64_t) re) / 2));
	std::string label = "ROH";
	if (cn >= 0) {
	  int32_t const icn = boost::math::iround(cn);
	  if (icn < refcn) label = "LOSS";
	  else if (icn > refcn) label = "GAIN";
	}
	runs.push_back(RohRun(std::string(hdr->target_name[refIndex]), rs, re, j - i + 1, nh, cn, label));
      }
      i = j + 1;
    }
  }

  // Runs of homozygosity
  template<typename TConfig>
  inline void
  writeRoh(TConfig const& c, std::vector<RohRun> const& runs, std::ostream& out) {
    double const floorQuantile = 0.25;
    double const minFloor = 0.002;
    double const zMax = 3.0;
    std::vector<double> fr;
    for(uint32_t i = 0; i < runs.size(); ++i) fr.push_back((double) runs[i].het / (double) std::max(runs[i].sites, (uint32_t) 1));
    std::sort(fr.begin(), fr.end());
    double const fl = (fr.empty()) ? minFloor : std::max(minFloor, fr[std::min((std::size_t) (floorQuantile * fr.size()), fr.size() - 1)]);
    uint32_t rohId = 0;
    for(uint32_t i = 0; i < runs.size(); ++i) {
      if (runs[i].end - runs[i].start < (int32_t) c.rohMinLen) continue;
      double const expHet = fl * (double) runs[i].sites;
      if ((double) runs[i].het > expHet + zMax * std::sqrt(expHet)) continue;
      out << runs[i].chr << '\t' << runs[i].start << '\t' << runs[i].end << "\tROH" << (++rohId) << '\t' << runs[i].sites << '\t' << runs[i].het << '\t' << std::fixed << std::setprecision(2) << runs[i].cn << '\t' << runs[i].label << '\n';
    }
  }

  // piecewise segmentation
  inline void
  cnvSegment(std::vector<double> const& y, double const beta, int32_t const kmin, std::vector<int32_t>& bnd) {
    int32_t N = (int32_t) y.size();
    bnd.clear();
    if (N < 2 * kmin) return; // one segment
    std::vector<double> S1(N + 1, 0.0);
    std::vector<double> S2(N + 1, 0.0);
    for(int32_t i = 0; i < N; ++i) {
      S1[i+1] = S1[i] + y[i];
      S2[i+1] = S2[i] + y[i] * y[i];
    }
    std::vector<double> F(N + 1, 0.0);
    std::vector<int32_t> prev(N + 1, 0);
    F[0] = -beta;
    std::vector<int32_t> R;
    for(int32_t t = kmin; t <= N; ++t) {
      if ((t == kmin) || (t >= 2 * kmin)) R.push_back(t - kmin);
      double best = std::numeric_limits<double>::max();
      int32_t bestS = 0;
      for(uint32_t ri = 0; ri < R.size(); ++ri) {
	int32_t s = R[ri];
	double n = (double) (t - s);
	double sm = S1[t] - S1[s];
	double val = F[s] + ((S2[t] - S2[s]) - sm * sm / n) + beta;
	if (val < best) {
	  best = val;
	  bestS = s;
	}
      }
      F[t] = best;
      prev[t] = bestS;
      
      // Prune
      std::vector<int32_t> Rn;
      Rn.reserve(R.size());
      for(uint32_t ri = 0; ri < R.size(); ++ri) {
	int32_t s = R[ri];
	double n = (double) (t - s);
	double sm = S1[t] - S1[s];
	if (F[s] + ((S2[t] - S2[s]) - sm * sm / n) <= F[t]) Rn.push_back(s);
      }
      R = Rn;
    }
    
    // Backtrack internal boundaries
    std::vector<int32_t> rev;
    int32_t t = N;
    while (t > 0) {
      int32_t s = prev[t];
      if (s > 0) rev.push_back(s);
      if (s >= t) break;
      t = s;
    }
    for(int32_t i = (int32_t) rev.size() - 1; i >= 0; --i) bnd.push_back(rev[i]);
  }

  // Segmentation
  inline void
  cnvSegmentMulti(std::vector< std::vector<double> > const& ch, std::vector<double> const& sig, double const beta, int32_t const kmin, std::vector<int32_t>& bnd) {
    uint32_t const K = ch.size();
    int32_t N = (int32_t) ch[0].size();
    bnd.clear();
    if (N < 2 * kmin) return;
    std::vector< std::vector<double> > S1(K, std::vector<double>(N + 1, 0.0));
    std::vector< std::vector<double> > S2(K, std::vector<double>(N + 1, 0.0));
    std::vector< std::vector<int32_t> > C(K, std::vector<int32_t>(N + 1, 0));
    for(uint32_t k = 0; k < K; ++k) {
      for(int32_t i = 0; i < N; ++i) {
	bool const def = ((k == 0) || (ch[k][i] >= 0));
	S1[k][i+1] = S1[k][i] + (def ? ch[k][i] : 0.0);
	S2[k][i+1] = S2[k][i] + (def ? ch[k][i] * ch[k][i] : 0.0);
	C[k][i+1] = C[k][i] + (def ? 1 : 0);
      }
    }
    auto cost = [&](int32_t const s, int32_t const t) {
      double c = 0;
      for(uint32_t k = 0; k < K; ++k) {
	int32_t const nk = C[k][t] - C[k][s];
	if (nk < 1) continue;
	double const sm = S1[k][t] - S1[k][s];
	c += ((S2[k][t] - S2[k][s]) - sm * sm / (double) nk) / (sig[k] * sig[k]);
      }
      return c;
    };
    std::vector<double> F(N + 1, 0.0);
    std::vector<int32_t> prev(N + 1, 0);
    F[0] = -beta;
    std::vector<int32_t> R;
    for(int32_t t = kmin; t <= N; ++t) {
      if ((t == kmin) || (t >= 2 * kmin)) R.push_back(t - kmin);
      double best = std::numeric_limits<double>::max();
      int32_t bestS = 0;
      std::vector<double> cst(R.size(), 0.0);
      for(uint32_t ri = 0; ri < R.size(); ++ri) {
	cst[ri] = cost(R[ri], t);
	double const val = F[R[ri]] + cst[ri] + beta;
	if (val < best) {
	  best = val;
	  bestS = R[ri];
	}
      }
      F[t] = best;
      prev[t] = bestS;
      std::vector<int32_t> Rn;
      Rn.reserve(R.size());
      for(uint32_t ri = 0; ri < R.size(); ++ri) {
	if (F[R[ri]] + cst[ri] <= F[t]) Rn.push_back(R[ri]);
      }
      R = Rn;
    }
    std::vector<int32_t> rev;
    int32_t t = N;
    while (t > 0) {
      int32_t s = prev[t];
      if (s > 0) rev.push_back(s);
      if (s >= t) break;
      t = s;
    }
    for(int32_t i = (int32_t) rev.size() - 1; i >= 0; --i) bnd.push_back(rev[i]);
  }

  // Noise estimation
  inline double
  _seriesNoise(std::vector<double> const& x, double const floorSd) {
    std::vector<double> diff;
    for(uint32_t i = 1; i < x.size(); ++i) {
      if ((x[i] >= 0) && (x[i-1] >= 0)) diff.push_back(std::abs(x[i] - x[i-1]));
    }
    if (diff.size() < 10) return floorSd;
    std::sort(diff.begin(), diff.end());
    return std::max(floorSd, diff[diff.size() / 2] / 0.9539);
  }

  // Segment read-depth
  template<typename TConfig, typename TGcBias, typename TCoverage>
  inline void
  segmentRD(TConfig const& c, std::pair<uint32_t, uint32_t> const& gcbound, std::vector<uint16_t> const& gcContent, std::vector<uint16_t> const& uniqContent, TGcBias const& gcbias, std::vector<float> const& tileFac, uint32_t const regWin, TCoverage const& cov, bam_hdr_t const* hdr, int32_t const refIndex, std::vector<SVBreakpoint> const& chrbp, std::vector<SvInterval> const& chrsv, DepthTrack const& dt, std::vector<std::pair<int32_t, int32_t> > const& naiv, std::vector<AlleleCount> const& snvChr, BafModel const& bm, bool const useBaf, std::vector<CNV>& cnvs) {
    int32_t reflen = (int32_t) hdr->target_len[refIndex];
    int32_t kmin = std::max(1, (int32_t) c.minSegWin);
    int32_t bpTol = (int32_t) (2 * c.minClip);
    
    // Segment at the window resolution
    double pcfTargetExp = (c.targetExpCov > 0) ? c.targetExpCov : 0.0;
    int32_t pcfWinBases = (c.window_size > 0) ? (int32_t) c.window_size : std::max(1, (int32_t) c.minCnvSize);

    // Per-window profile using log2 scale
    double const rFloor = 1.0 / 64.0;
    std::vector<double> z;
    std::vector<double> wcov;
    std::vector<double> wexp;
    std::vector<int32_t> ws;
    std::vector<int32_t> we;
    std::vector<bool> gapStart;
    {
      double covsum = 0;
      double expraw = 0;
      double expcor = 0;
      int32_t winlen = 0;
      int32_t start = -1;
      int32_t last = -1;
      bool runStart = true;
      uint32_t naIdx = 0;
      for(int32_t pos = 0; pos < reflen; ++pos) {
	// Crossed NA gap
	while ((naIdx < naiv.size()) && (pos >= naiv[naIdx].second)) {
	  if (start >= 0) {
	    double r = (expcor > 0) ? (covsum / expcor) : 1.0;
	    z.push_back(std::log2(std::max(r, rFloor)));
	    wcov.push_back(covsum);
	    wexp.push_back(expcor);
	    ws.push_back(start);
	    we.push_back(last + 1);
	    gapStart.push_back(runStart);
	    runStart = false;
	    covsum = 0;
	    expraw = 0;
	    expcor = 0;
	    winlen = 0;
	    start = -1;
	  }
	  runStart = true;
	  ++naIdx;
	}
	if (_posUsed(dt, c, gcContent, uniqContent, gcbound, pos)) {
	  if (start < 0) start = pos;
	  double e1 = _expCov(dt, gcbias, gcContent[pos]);
	  covsum += cov[pos];
	  expraw += e1;
	  expcor += e1 * (tileFac.empty() ? 1.0 : (double) tileFac[pos / regWin]);
	  last = pos;
	  ++winlen;
	  bool close = (pcfTargetExp > 0) ? (expraw >= pcfTargetExp) : (winlen >= pcfWinBases);
	  if (close) {
	    double r = (expcor > 0) ? (covsum / expcor) : 1.0;
	    z.push_back(std::log2(std::max(r, rFloor)));
	    wcov.push_back(covsum);
	    wexp.push_back(expcor);
	    ws.push_back(start);
	    we.push_back(pos + 1);
	    gapStart.push_back(runStart);
	    runStart = false;
	    covsum = 0;
	    expraw = 0;
	    expcor = 0;
	    winlen = 0;
	    start = -1;
	  }
	}
      }
      if ((winlen > 0) && (start >= 0)) {
	double r = (expcor > 0) ? (covsum / expcor) : 1.0;
	z.push_back(std::log2(std::max(r, rFloor)));
	wcov.push_back(covsum);
	wexp.push_back(expcor);
	ws.push_back(start);
	we.push_back(last + 1);
	gapStart.push_back(runStart);
	runStart = false;
      }
    }
    int32_t N = (int32_t) z.size();
    if (N < 1) return;

    // per-window noise
    double sigma = 0.02;
    if (N > 1) {
      std::vector<double> diff;
      diff.reserve(N - 1);
      for(int32_t i = 1; i < N; ++i) diff.push_back(std::abs(z[i] - z[i-1]));
      std::sort(diff.begin(), diff.end());
      sigma = diff[diff.size() / 2] / 0.9539;
    }
    if (sigma < 0.02) sigma = 0.02;

    // BAF
    std::vector<double> bafw;
    std::vector<double> hetw;
    double sigmaB = 0.02;
    double sigmaH = 0.02;
    if (useBaf) {
      uint32_t const minHetWin = 20;
      uint32_t const minSitesWin = 30;
      bafw.resize(N, -1.0);
      hetw.resize(N, -1.0);
      for(int32_t w = 0; w < N; ++w) {
	double ll = 0;
	BinBaf bb = binBaf(snvChr, ws[w], we[w], minHetWin, bm, ll);
	bafw[w] = bb.baf;
	if ((c.bafTypicalHet >= 0.5) && (bb.nsites >= minSitesWin)) hetw[w] = (double) bb.nhet / (double) bb.nsites;
      }
      sigmaB = _seriesNoise(bafw, 0.02);
      sigmaH = _seriesNoise(hetw, 0.02);
    }

    // Segmentation
    double beta = c.penalty * sigma * sigma * std::log((double) std::max(N, 2));
    std::vector<int32_t> pcfbnd;
    if (useBaf) {
      std::vector< std::vector<double> > ch;
      ch.push_back(z);
      ch.push_back(bafw);
      ch.push_back(hetw);
      std::vector<double> sig;
      sig.push_back(sigma);
      sig.push_back(sigmaB);
      sig.push_back(sigmaH);
      cnvSegmentMulti(ch, sig, c.penalty * (double) ch.size() * std::log((double) std::max(N, 2)), kmin, pcfbnd);
    } else cnvSegment(z, beta, kmin, pcfbnd);

    // Boundary set
    std::vector<CnvBoundary> B;
    B.push_back(CnvBoundary(0, -1, 0));
    for(uint32_t i = 0; i < pcfbnd.size(); ++i) B.push_back(CnvBoundary(pcfbnd[i], -1, 0));
    B.push_back(CnvBoundary(N, -1, 0));

    // Unmappable gap
    for(int32_t i = 1; i < N; ++i) if (gapStart[i]) B.push_back(CnvBoundary(i, -1, 0));

    // SV candidates?
    int32_t const svCandWin = 10;
    std::vector<SVBreakpoint> bps(chrbp.begin(), chrbp.end());
    std::vector<uint32_t> svCand;
    for(uint32_t k = 0; k < chrsv.size(); ++k) {
      int32_t const wiS = (int32_t) (std::lower_bound(ws.begin(), ws.end(), chrsv[k].start) - ws.begin());
      int32_t const wiE = (int32_t) (std::lower_bound(ws.begin(), ws.end(), chrsv[k].end) - ws.begin());
      if (wiE - wiS >= 2) {
	if (_robustShift(c, dt, gcbound, gcContent, uniqContent, gcbias, cov, refIndex, 0, chrsv[k].end, chrsv[k].start)) bps.push_back(SVBreakpoint(chrsv[k].start, -bpTol, bpTol, 100, chrsv[k].support, true));
	if (_robustShift(c, dt, gcbound, gcContent, uniqContent, gcbias, cov, refIndex, chrsv[k].start, reflen, chrsv[k].end)) bps.push_back(SVBreakpoint(chrsv[k].end, -bpTol, bpTol, 100, chrsv[k].support, true));
      }
      if (wiE - wiS <= svCandWin) svCand.push_back(k);
    }
    std::sort(bps.begin(), bps.end());

    // Refine with split-reads and SV breakpoints
    std::vector<int32_t> bpDist(B.size(), -1);
    for(uint32_t k = 0; k < bps.size(); ++k) {
      int32_t bppos = bps[k].pos;
      int32_t lo = 0, hi = N;
      while (lo < hi) {
	int32_t mid = (lo + hi) / 2;
	if (ws[mid] < bppos) lo = mid + 1;
	else hi = mid;
      }
      int32_t wi = lo;
      if ((wi <= 0) || (wi >= N)) continue;
      int32_t bi = -1;
      for(uint32_t b = 0; b < B.size(); ++b) {
	if ((B[b].w <= 0) || (B[b].w >= N)) continue;
	if ((bi < 0) || (std::abs(B[b].w - wi) < std::abs(B[bi].w - wi))) bi = (int32_t) b;
      }
      if ((bi < 0) || (std::abs(B[bi].w - wi) > 1)) {
	if ((!c.somatic) && (!bps[k].sv)) continue;
	B.push_back(CnvBoundary(wi, bppos, bps[k].support));
	bpDist.push_back(std::abs(bppos - ws[wi]));
	continue;
      }
      if ((gapStart[B[bi].w]) && (!bps[k].sv)) continue;
      int32_t d = std::abs(bppos - ws[B[bi].w]);
      if ((bpDist[bi] < 0) || (d < bpDist[bi])) {
	bpDist[bi] = d;
	B[bi].bp = bppos;
	B[bi].sr = bps[k].support;
      }
    }
    std::sort(B.begin(), B.end());
    B.erase(std::unique(B.begin(), B.end(), [](CnvBoundary const& a, CnvBoundary const& b){ return a.w == b.w; }), B.end());

    // Segment sums
    uint32_t ns = B.size() - 1;
    std::vector<double> segcov(ns, 0);
    std::vector<double> segexp(ns, 0);
    std::vector<int32_t> segnw(ns, 0);
    std::vector<double> segbaf(ns, 0);
    std::vector<int32_t> segnb(ns, 0);
    std::vector<double> seghet(ns, 0);
    std::vector<int32_t> segnh(ns, 0);
    for(uint32_t s = 0; s < ns; ++s) {
      for(int32_t w = B[s].w; w < B[s+1].w; ++w) {
	segcov[s] += wcov[w];
	segexp[s] += wexp[w];
	++segnw[s];
	if (useBaf) {
	  if (bafw[w] >= 0) { segbaf[s] += bafw[w]; ++segnb[s]; }
	  if (hetw[w] >= 0) { seghet[s] += hetw[w]; ++segnh[s]; }
	}
      }
    }
    double const hetTol = 0.25;

    // Merge neighbours
    double const zK = 3.0;
    double const zFloor = c.cnMergeTol;
    double const zBp = std::sqrt(c.penalty * std::log((double) std::max(N, 2)));
    while (ns > 1) {
      int32_t best = -1;
      double bestDz = 0;
      for(uint32_t s = 0; s + 1 < ns; ++s) {
	double rL = (segexp[s] > 0) ? (segcov[s] / segexp[s]) : 1.0;
	double rR = (segexp[s+1] > 0) ? (segcov[s+1] / segexp[s+1]) : 1.0;
	double dz = std::abs(std::log2(std::max(rL, rFloor)) - std::log2(std::max(rR, rFloor)));
	int32_t const posL = (int32_t) (((int64_t) ws[B[s].w] + (int64_t) we[B[s+1].w - 1]) / 2);
	int32_t const posR = (int32_t) (((int64_t) ws[B[s+1].w] + (int64_t) we[B[s+2].w - 1]) / 2);
	double dcn = std::abs(_ratioToCN(c, rL, refIndex, posL) - _ratioToCN(c, rR, refIndex, posR));
	double se = sigma * std::sqrt(1.0 / (double) std::max(segnw[s], 1) + 1.0 / (double) std::max(segnw[s+1], 1));
	double tol = std::max(zFloor, zK * se);
	bool gapB = (B[s+1].w < N) && gapStart[B[s+1].w];
	bool sameState = (dcn < c.cnMergeCN);
	if ((useBaf) && (sameState)) {
	  // Same (major, minor) state
	  double const cnL = _ratioToCN(c, rL, refIndex, posL);
	  double const cnR = _ratioToCN(c, rR, refIndex, posR);
	  double const bL = (segnb[s] > 0) ? (segbaf[s] / segnb[s]) : -1.0;
	  double const bR = (segnb[s+1] > 0) ? (segbaf[s+1] / segnb[s+1]) : -1.0;
	  if ((bL >= 0) && (bR >= 0)) {
	    int32_t majL = -1, minL = -1, majR = -1, minR = -1;
	    _alleleCN(c, refIndex, posL, cnL, bL, majL, minL);
	    _alleleCN(c, refIndex, posR, cnR, bR, majR, minR);
	    if ((majL >= 0) && (majR >= 0) && ((majL != majR) || (minL != minR))) sameState = false;
	  }
	  if ((segnh[s] > 0) && (segnh[s+1] > 0) && (c.bafTypicalHet >= 0.5)) {
	    bool const lohL = (seghet[s] / segnh[s] < hetTol * c.bafTypicalHet);
	    bool const lohR = (seghet[s+1] / segnh[s+1] < hetTol * c.bafTypicalHet);
	    if (lohL != lohR) sameState = false;
	  }
	}
	bool mergeable = false;
	bool const srB = (B[s+1].bp >= 0);   // split-read supported boundary
	bool const srMerge = (!srB) || ((sameState) && (dz < std::max(zFloor, zBp * se)));
	if (!gapB) mergeable = (srMerge) && ((useBaf || srB) ? sameState : ((dz < tol) || sameState));
	else if ((sameState) && (srMerge)) {
	  int32_t gapLen = ws[B[s+1].w] - we[B[s+1].w - 1];
	  mergeable = (gapLen <= (int32_t) c.cnMergeGap);
	}
	if ((mergeable) && ((best < 0) || (dcn < bestDz))) {
	  best = (int32_t) s;
	  bestDz = dcn;
	}
      }
      if (best < 0) break;
      uint32_t s = (uint32_t) best;
      segcov[s] += segcov[s+1];
      segexp[s] += segexp[s+1];
      segnw[s] += segnw[s+1];
      segbaf[s] += segbaf[s+1];
      segnb[s] += segnb[s+1];
      seghet[s] += seghet[s+1];
      segnh[s] += segnh[s+1];
      B.erase(B.begin() + s + 1);
      segcov.erase(segcov.begin() + s + 1);
      segexp.erase(segexp.begin() + s + 1);
      segnw.erase(segnw.begin() + s + 1);
      segbaf.erase(segbaf.begin() + s + 1);
      segnb.erase(segnb.begin() + s + 1);
      seghet.erase(seghet.begin() + s + 1);
      segnh.erase(segnh.begin() + s + 1);
      --ns;
    }

    // Output segments
    uint32_t const segBegin = cnvs.size();
    for(uint32_t s = 0; s < ns; ++s) {
      int32_t wa = B[s].w;
      int32_t wb = B[s+1].w;
      if (wb <= wa) continue;
      bool useLbp = (B[s].bp >= 0);
      bool useRbp = (B[s+1].bp >= 0);
      int32_t start = useLbp ? B[s].bp : ws[wa];
      int32_t end = useRbp ? B[s+1].bp : we[wb-1];
      int32_t cil = useLbp ? (start - bpTol) : ws[wa];
      int32_t cih = useLbp ? (start + bpTol) : (we[wa] - 1);
      int32_t cel = useRbp ? (end - bpTol) : ws[wb-1];
      int32_t ceh = useRbp ? (end + bpTol) : (we[wb-1]);
      double cn = (segexp[s] > 0) ? _ratioToCN(c, segcov[s] / segexp[s], refIndex, (int32_t) (((int64_t) start + (int64_t) end) / 2)) : (double) c.ploidy;
      CNV cnvRec(refIndex, start, end, cil, cih, cel, ceh, cn, 1.0);
      cnvRec.srleft = useLbp ? B[s].sr : 0;
      cnvRec.srright = useRbp ? B[s+1].sr : 0;
      int64_t wsum = 0;
      for(int32_t k = wa; k < wb; ++k) wsum += (int64_t) (we[k] - ws[k]);
      cnvRec.window = (wb > wa) ? (int32_t) (wsum / (wb - wa)) : (end - start);
      cnvs.push_back(cnvRec);
    }

    // SV candidates
    if (!svCand.empty()) {
      double const minCnShift = 0.5;
      double const roDup = 0.8;
      uint32_t const segEnd = cnvs.size();
      for(uint32_t i = 0; i < svCand.size(); ++i) {
	SvInterval const& sv = chrsv[svCand[i]];
	bool dup = false;
	for(uint32_t n = segBegin; (n < cnvs.size()) && (!dup); ++n) {
	  double const ov = (double) (std::min(sv.end, cnvs[n].end) - std::max(sv.start, cnvs[n].start));
	  if ((ov > 0) && (ov >= roDup * (double) (sv.end - sv.start)) && (ov >= roDup * (double) (cnvs[n].end - cnvs[n].start))) {
	    dup = true;
	    cnvs[n].svcand = true;
	  }
	}
	if (dup) continue;
	int32_t const mid = (int32_t) (((int64_t) sv.start + (int64_t) sv.end) / 2);
	int32_t seg = -1;
	for(uint32_t n = segBegin; n < segEnd; ++n) {
	  if ((cnvs[n].start <= mid) && (mid < cnvs[n].end)) {
	    seg = (int32_t) n;
	    break;
	  }
	}
	if (seg < 0) continue;
	int32_t const flankMax = std::min(2000000, std::max(50000, 5 * (sv.end - sv.start)));
	int32_t const fl = std::max(cnvs[seg].start, sv.start - flankMax);
	int32_t const fr = std::min(cnvs[seg].end, sv.end + flankMax);
	double bgcov = 0, bgexp = 0;
	int32_t bgused = 0;
	for(int32_t p = fl; p < sv.start; ++p) {
	  if (_posUsed(dt, c, gcContent, uniqContent, gcbound, p)) {
	    bgcov += cov[p];
	    bgexp += _expCov(dt, gcbias, gcContent[p]) * (tileFac.empty() ? 1.0 : (double) tileFac[p / regWin]);
	    ++bgused;
	  }
	}
	for(int32_t p = std::max(fl, sv.end); (p < fr) && (p < reflen); ++p) {
	  if (_posUsed(dt, c, gcContent, uniqContent, gcbound, p)) {
	    bgcov += cov[p];
	    bgexp += _expCov(dt, gcbias, gcContent[p]) * (tileFac.empty() ? 1.0 : (double) tileFac[p / regWin]);
	    ++bgused;
	  }
	}
	if ((bgexp <= 0) || (2 * bgused < (sv.end - sv.start))) continue;
	double const cnBg = _ratioToCN(c, bgcov / bgexp, refIndex, mid);
	if (cnBg > 2.0 * (double) _refCN(c, refIndex, mid) + 2.0) continue;
	// CN of the SV interval
	double covsum = 0, expcov = 0;
	int32_t used = 0;
	for(int32_t p = sv.start; (p < sv.end) && (p < reflen); ++p) {
	  if (_posUsed(dt, c, gcContent, uniqContent, gcbound, p)) {
	    covsum += cov[p];
	    expcov += _expCov(dt, gcbias, gcContent[p]) * (tileFac.empty() ? 1.0 : (double) tileFac[p / regWin]);
	    ++used;
	  }
	}
	if ((expcov <= 0) || (2 * used < (sv.end - sv.start))) continue;
	double const cnIn = _ratioToCN(c, covsum / expcov, refIndex, mid);
	if (sv.dup) {
	  if (cnIn < cnBg + minCnShift) continue;
	} else {
	  if (cnIn > cnBg - minCnShift) continue;
	}
	CNV cnvRec(refIndex, sv.start, sv.end, sv.start - bpTol, sv.start + bpTol, sv.end - bpTol, sv.end + bpTol, cnIn, (double) used / (double) (sv.end - sv.start));
	cnvRec.srleft = sv.support;
	cnvRec.srright = sv.support;
	cnvRec.window = sv.end - sv.start;
	cnvRec.svcand = true;
	cnvRec.svextra = true;
	cnvs.push_back(cnvRec);
      }
    }
  }

  // Parse DEL and DUP
  template<typename TConfig>
  inline bool
  parseSvFile(TConfig const& c, bam_hdr_t* hd, std::vector< std::vector<SvInterval> >& svs) {
    svs.clear();
    svs.resize(hd->n_targets);
    htsFile* ifile = bcf_open(c.svfile.string().c_str(), "r");
    if (ifile == NULL) return false;
    bcf_hdr_t* hdr = bcf_hdr_read(ifile);
    if (hdr == NULL) {
      bcf_close(ifile);
      return false;
    }
    int32_t sampleIdx = -1;
    for(int32_t i = 0; i < bcf_hdr_nsamples(hdr); ++i) {
      if (std::string(hdr->samples[i]) == c.sampleName) sampleIdx = i;
    }
    if ((bcf_hdr_nsamples(hdr) > 0) && (sampleIdx < 0)) std::cerr << "Warning: Sample " << c.sampleName << " is not in the SV file, all records are used regardless of genotype." << std::endl;
    char passFilter[] = "PASS";
    bcf1_t* rec = bcf_init();
    int32_t nsvend = 0;
    int32_t* svend = NULL;
    int32_t nsvlen = 0;
    int32_t* svlen = NULL;
    int32_t nsvt = 0;
    char* svt = NULL;
    int32_t npe = 0;
    int32_t* pe = NULL;
    int32_t nsr = 0;
    int32_t* sr = NULL;
    int32_t ngt = 0;
    int32_t* gt = NULL;
    while (bcf_read(ifile, hdr, rec) == 0) {
      bcf_unpack(rec, BCF_UN_ALL);
      if (bcf_get_info_string(hdr, rec, "SVTYPE", &svt, &nsvt) <= 0) continue;
      std::string const svtype(svt);
      bool const dup = (svtype.compare(0, 3, "DUP") == 0);   // DUP, DUP:TANDEM
      if ((!dup) && (svtype != "DEL")) continue;
      if ((rec->d.n_flt > 0) && (!bcf_has_filter(hdr, rec, passFilter))) continue;
      int32_t const tid = bam_name2id(hd, bcf_hdr_id2name(hdr, rec->rid));
      if (tid < 0) continue;
      int32_t end = -1;
      if (bcf_get_info_int32(hdr, rec, "END", &svend, &nsvend) > 0) end = *svend;
      else if (bcf_get_info_int32(hdr, rec, "SVLEN", &svlen, &nsvlen) > 0) end = rec->pos + std::abs(*svlen);
      if ((end - rec->pos < (int32_t) c.minCnvSize) || (end > (int32_t) hd->target_len[tid])) continue;
      if ((sampleIdx >= 0) && (bcf_get_genotypes(hdr, rec, &gt, &ngt) > 0)) {
	int32_t const pl = ngt / bcf_hdr_nsamples(hdr);
	bool carrier = false;
	for(int32_t k = 0; k < pl; ++k) {
	  int32_t const a = gt[sampleIdx * pl + k];
	  if ((a == bcf_int32_vector_end) || (bcf_gt_is_missing(a))) continue;
	  if (bcf_gt_allele(a) > 0) carrier = true;
	}
	if (!carrier) continue;
      }
      int32_t support = 0;
      if (bcf_get_info_int32(hdr, rec, "PE", &pe, &npe) > 0) support += *pe;
      if (bcf_get_info_int32(hdr, rec, "SR", &sr, &nsr) > 0) support += *sr;
      if (support <= 0) support = 1;
      svs[tid].push_back(SvInterval(rec->pos, end, support, dup));
    }
    for(uint32_t i = 0; i < svs.size(); ++i) std::sort(svs[i].begin(), svs[i].end());
    // Clean-up
    free(svend);
    free(svlen);
    free(svt);
    free(pe);
    free(sr);
    free(gt);
    bcf_hdr_destroy(hdr);
    bcf_destroy(rec);
    bcf_close(ifile);
    return true;
  }

  // Parse Delly CNV VCF file
  template<typename TConfig>
  inline void
  parseVcfCNV(TConfig const& c, bam_hdr_t* hd, std::vector<CNV>& cnvs) {
    // Load bcf file
    htsFile* ifile = bcf_open(c.genofile.string().c_str(), "r");
    bcf_hdr_t* hdr = bcf_hdr_read(ifile);
    bcf1_t* rec = bcf_init();

    // Parse bcf
    int32_t nsvend = 0;
    int32_t* svend = NULL;
    int32_t ncipos = 0;
    int32_t* cipos = NULL;
    int32_t nmp = 0;
    float* mp = NULL;
    int32_t nsrl = 0;
    int32_t* srl = NULL;
    int32_t nsrr = 0;
    int32_t* srr = NULL;
    int32_t nwin = 0;
    int32_t* win = NULL;
    int32_t nsvt = 0;
    char* svt = NULL;
    int32_t nmethod = 0;
    char* method = NULL;
    uint16_t wimethod = 0; 
    while (bcf_read(ifile, hdr, rec) == 0) {
      bcf_unpack(rec, BCF_UN_SHR);

      // Delly BCF file?
      if (!wimethod) {
	wimethod = 2;
	if (bcf_get_info_string(hdr, rec, "SVMETHOD", &method, &nmethod) > 0) {
	  std::string mstr = std::string(method);
	  if ((mstr.size() >= 10) && (mstr.substr(0, 10)  == "EMBL.DELLY")) wimethod = 1;
	}
      }

      // Delly
      if (wimethod == 1) {
	// Fill SV record
	CNV cnv;
	std::string chrName = bcf_hdr_id2name(hdr, rec->rid);
	int32_t tid = bam_name2id(hd, chrName.c_str());
	if ((tid < 0) || (rec->pos >= (int32_t) hd->target_len[tid])) continue;
	cnv.chr = tid;
	cnv.start = rec->pos;
	cnv.qval = rec->qual;
	if ((rec->d.id != NULL) && (std::string(rec->d.id) != ".")) cnv.id = std::string(rec->d.id);

	// Parse CNV type
	if (bcf_get_info_string(hdr, rec, "SVTYPE", &svt, &nsvt) > 0) {
	  if (std::string(svt) != "CNV") continue;
	} else continue;
      
	// Parse INFO
	if (bcf_get_info_int32(hdr, rec, "END", &svend, &nsvend) > 0) cnv.end = *svend;
	else continue;
	if (bcf_get_info_int32(hdr, rec, "CIPOS", &cipos, &ncipos) > 0) {
	  cnv.ciposlow = cnv.start + cipos[0];
	  cnv.ciposhigh = cnv.start + cipos[1];
	} else {
	  cnv.ciposlow = cnv.start - 50;
	  cnv.ciposhigh = cnv.start + 50;
	}
	if (bcf_get_info_int32(hdr, rec, "CIEND", &cipos, &ncipos) > 0) {
	  cnv.ciendlow = cnv.end + cipos[0];
	  cnv.ciendhigh = cnv.end + cipos[1];
	} else {
	  cnv.ciendlow = cnv.end - 50;
	  cnv.ciendhigh = cnv.end + 50;
	}
	if (bcf_get_info_float(hdr, rec, "MP", &mp, &nmp) > 0) cnv.mappable = (double) *mp;
	else cnv.mappable = 0;
	if (bcf_get_info_int32(hdr, rec, "SRL", &srl, &nsrl) > 0) cnv.srleft = *srl;
	else cnv.srleft = 0;
	if (bcf_get_info_int32(hdr, rec, "SRR", &srr, &nsrr) > 0) cnv.srright = *srr;
	else cnv.srright = 0;
	if (bcf_get_info_int32(hdr, rec, "WINDOW", &win, &nwin) > 0) cnv.window = *win;
	else cnv.window = -1;
	cnv.svcand = (bcf_get_info_flag(hdr, rec, "SVCAND", 0, 0) > 0);
	cnv.svextra = cnv.svcand;
	if (bcf_get_info_int32(hdr, rec, "SUPPLOSS", &srl, &nsrl) > 0) cnv.suppLoss = *srl;
	if (bcf_get_info_int32(hdr, rec, "SUPPGAIN", &srl, &nsrl) > 0) cnv.suppGain = *srl;

	cnvs.push_back(cnv);
      }
    }
    // Clean-up
    free(svend);
    free(svt);
    free(method);
    free(cipos);
    free(mp);
    free(srl);
    free(srr);
    free(win);

    // Close VCF
    bcf_hdr_destroy(hdr);
    bcf_close(ifile);
    bcf_destroy(rec);
  }

  
  template<typename TConfig>
  inline void
  cnvVCF(TConfig const& c, std::vector<CNV> const& cnvs) {
    // Open one bam file header
    samFile* samfile = sam_open(c.bamFile.string().c_str(), "r");
    hts_set_fai_filename(samfile, c.genome.string().c_str());
    bam_hdr_t* bamhd = sam_hdr_read(samfile);

    // Output all copy-number variants
    std::string fmtout = "wb";
    if (c.outfile.string() == "-") fmtout = "w";
    htsFile *fp = hts_open(c.outfile.string().c_str(), fmtout.c_str());
    bcf_hdr_t *hdr = bcf_hdr_init("w");

    // Print vcf header
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    boost::gregorian::date today = now.date();
    std::string datestr("##fileDate=");
    datestr += boost::gregorian::to_iso_string(today);
    bcf_hdr_append(hdr, datestr.c_str());
    bcf_hdr_append(hdr, "##ALT=<ID=CNV,Description=\"copy-number variants\">");
    bcf_hdr_append(hdr, "##FILTER=<ID=LowQual,Description=\"Poor quality copy-number variant\">");
    bcf_hdr_append(hdr, "##INFO=<ID=CIEND,Number=2,Type=Integer,Description=\"Confidence interval around END\">");
    bcf_hdr_append(hdr, "##INFO=<ID=CIPOS,Number=2,Type=Integer,Description=\"Confidence interval around POS\">");
    bcf_hdr_append(hdr, "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the copy-number variant\">");
    bcf_hdr_append(hdr, "##INFO=<ID=MP,Number=1,Type=Float,Description=\"Callable fraction of the CNV span\">");
    bcf_hdr_append(hdr, "##INFO=<ID=UNIQ,Number=1,Type=Float,Description=\"Uniquely-mappable fraction\">");
    bcf_hdr_append(hdr, "##INFO=<ID=LC,Number=1,Type=Float,Description=\"Low-complexity fraction of the CNV\">");
    bcf_hdr_append(hdr, "##INFO=<ID=RDCNU,Number=1,Type=Float,Description=\"Est. copy number from the unique track\">");
    bcf_hdr_append(hdr, "##INFO=<ID=RDCNT,Number=1,Type=Float,Description=\"Est. copy number from the total depth track\">");
    bcf_hdr_append(hdr, "##INFO=<ID=SRL,Number=1,Type=Integer,Description=\"Split-read support at the left breakpoint\">");
    bcf_hdr_append(hdr, "##INFO=<ID=SRR,Number=1,Type=Integer,Description=\"Split-read support at the right breakpoint\">");
    bcf_hdr_append(hdr, "##INFO=<ID=WINDOW,Number=1,Type=Integer,Description=\"Auto-window size\">");
    bcf_hdr_append(hdr, "##INFO=<ID=SVCAND,Number=0,Type=Flag,Description=\"CNV candidate derived from SV\">");
    bcf_hdr_append(hdr, "##INFO=<ID=SUPPLOSS,Number=1,Type=Integer,Description=\"#Samples supporting a loss\">");
    bcf_hdr_append(hdr, "##INFO=<ID=SUPPGAIN,Number=1,Type=Integer,Description=\"#Samples supporting a gain\">");
    bcf_hdr_append(hdr, "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Imprecise copy-number variant\">");
    bcf_hdr_append(hdr, "##INFO=<ID=PRECISE,Number=0,Type=Flag,Description=\"Precise copy-number variant\">");
    bcf_hdr_append(hdr, "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">");
    bcf_hdr_append(hdr, "##INFO=<ID=SVMETHOD,Number=1,Type=String,Description=\"Type of approach used to detect CNV\">");
    bcf_hdr_append(hdr, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
    bcf_hdr_append(hdr, "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Integer copy-number\">");
    bcf_hdr_append(hdr, "##FORMAT=<ID=CNL,Number=.,Type=Float,Description=\"Log10-scaled copy-number likelihoods\">");
    bcf_hdr_append(hdr, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">");
    bcf_hdr_append(hdr, "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Per-sample genotype filter\">");

    bcf_hdr_append(hdr, "##FORMAT=<ID=RDCN,Number=1,Type=Float,Description=\"Read-depth based copy-number estimate\">");
    bcf_hdr_append(hdr, "##FORMAT=<ID=RDSD,Number=1,Type=Float,Description=\"Read-depth standard deviation\">");
    if (c.hasSnvSites) {
      bcf_hdr_append(hdr, "##FORMAT=<ID=BAF,Number=1,Type=Float,Description=\"BAF of the het. SNV sites\">");
      bcf_hdr_append(hdr, "##FORMAT=<ID=NHET,Number=1,Type=Integer,Description=\"#Het. SNVs\">");
      bcf_hdr_append(hdr, "##FORMAT=<ID=NSITES,Number=1,Type=Integer,Description=\"#Covered SNV sites\">");
      bcf_hdr_append(hdr, "##FORMAT=<ID=CNMAJ,Number=1,Type=Integer,Description=\"Major allele CN\">");
      bcf_hdr_append(hdr, "##FORMAT=<ID=CNMIN,Number=1,Type=Integer,Description=\"Minor allele CN\">");
    }

    // Add reference
    std::string refloc("##reference=");
    refloc += c.genome.string();
    bcf_hdr_append(hdr, refloc.c_str());
    for (int i = 0; i<bamhd->n_targets; ++i) {
      std::string refname("##contig=<ID=");
      refname += std::string(bamhd->target_name[i]) + ",length=" + boost::lexical_cast<std::string>(bamhd->target_len[i]) + ">";
      bcf_hdr_append(hdr, refname.c_str());
    }
    // Add samples
    bcf_hdr_add_sample(hdr, c.sampleName.c_str());
    bcf_hdr_add_sample(hdr, NULL);
    if (bcf_hdr_write(fp, hdr) != 0) std::cerr << "Error: Failed to write BCF header!" << std::endl;

    // Segmentation BED output
    std::ofstream segOut;
    if (c.hasSegFile) segOut.open(c.segfile.string().c_str());

    uint32_t cnvid = 0;
    if (!cnvs.empty()) {
      // Genotype arrays
      int32_t *gts = (int*) malloc(bcf_hdr_nsamples(hdr) * 2 * sizeof(int));
      int32_t *gqval = (int*) malloc(bcf_hdr_nsamples(hdr) * sizeof(int));
      int32_t *cnval = (int*) malloc(bcf_hdr_nsamples(hdr) * sizeof(int));
      float *cnrdval = (float*) malloc(bcf_hdr_nsamples(hdr) * sizeof(float));
      float *cnsdval = (float*) malloc(bcf_hdr_nsamples(hdr) * sizeof(float));
      float *cnl = (float*) malloc(bcf_hdr_nsamples(hdr) * MAX_CN * sizeof(float));

      std::vector<std::string> ftarr;
      ftarr.resize(bcf_hdr_nsamples(hdr));
    
      // Iterate all structural variants
      now = boost::posix_time::second_clock::local_time();
      std::cerr << '[' << boost::posix_time::to_simple_string(now) << "] " << "Genotyping" << std::endl;
      bcf1_t *rec = bcf_init();
      for(uint32_t i = 0; i < cnvs.size(); ++i) {
	// Invalid CNV?
	if ((!c.hasGenoFile) && (cnvs[i].cn == -1)) continue;

	// Integer copy-number
	int32_t absCN = (cnvs[i].cnint >= 0) ? cnvs[i].cnint : (int32_t) boost::math::round(cnvs[i].cn);

	// Segmentation
	if ((c.hasSegFile) && (!cnvs[i].svextra)) segOut << bamhd->target_name[cnvs[i].chr] << '\t' << cnvs[i].start << '\t' << cnvs[i].end << "\tSEG" << (i + 1) << '\t' << cnvs[i].cn << '\n';

	// Only true CNVs, unless in genotyping mode
	if ((!c.hasGenoFile) && (!c.somatic) && (absCN == _refCN(c, cnvs[i].chr, _cnvMid(cnvs[i])))) continue;

	// Output main vcf fields
	rec->rid = bcf_hdr_name2id(hdr, bamhd->target_name[cnvs[i].chr]);
	int32_t svStartPos = cnvs[i].start;
	int32_t svEndPos = cnvs[i].end;
	if (svEndPos >= (int32_t) bamhd->target_len[cnvs[i].chr]) svEndPos = bamhd->target_len[cnvs[i].chr] - 1;
	rec->pos = svStartPos;
	std::string id;
	if ((c.hasGenoFile) && (!cnvs[i].id.empty())) id = cnvs[i].id;
	else {
	  id = "CNV";
	  std::string padNumber = boost::lexical_cast<std::string>(++cnvid);
	  padNumber.insert(padNumber.begin(), 8 - padNumber.length(), '0');
	  id += padNumber;
	}
	bcf_update_id(hdr, rec, id.c_str());
	std::string svtype = "CNV";
	std::string alleles = std::string(1, cnvs[i].refbase) + ",<" + svtype + ">";
	bcf_update_alleles_str(hdr, rec, alleles.c_str());
      
	// Add INFO fields
	if ((cnvs[i].srleft > 0) && (cnvs[i].srright > 0)) bcf_update_info_flag(hdr, rec, "PRECISE", NULL, 1);
	else bcf_update_info_flag(hdr, rec, "IMPRECISE", NULL, 1);

	bcf_update_info_string(hdr, rec, "SVTYPE", svtype.c_str());
	std::string dellyVersion("EMBL.DELLYv");
	dellyVersion += dellyVersionNumber;
	bcf_update_info_string(hdr,rec, "SVMETHOD", dellyVersion.c_str());
	int32_t tmpi = svEndPos;
	bcf_update_info_int32(hdr, rec, "END", &tmpi, 1);
	int32_t ciend[2];
	ciend[0] = cnvs[i].ciendlow - cnvs[i].end;
	ciend[1] = cnvs[i].ciendhigh - cnvs[i].end;
	int32_t cipos[2];
	cipos[0] = cnvs[i].ciposlow - cnvs[i].start;
	cipos[1] = cnvs[i].ciposhigh - cnvs[i].start;
	bcf_update_info_int32(hdr, rec, "CIPOS", cipos, 2);
	bcf_update_info_int32(hdr, rec, "CIEND", ciend, 2);
	float tmpf = cnvs[i].mappable;
	bcf_update_info_float(hdr, rec, "MP", &tmpf, 1);
	float uniqf = cnvs[i].uniqfrac;
	bcf_update_info_float(hdr, rec, "UNIQ", &uniqf, 1);
		float lctmp = cnvs[i].lowcomplex;
		bcf_update_info_float(hdr, rec, "LC", &lctmp, 1);
	float rdcnutmp = cnvs[i].rdcnu;
	bcf_update_info_float(hdr, rec, "RDCNU", &rdcnutmp, 1);
	float rdcnttmp = cnvs[i].rdcnt;
	bcf_update_info_float(hdr, rec, "RDCNT", &rdcnttmp, 1);
	int32_t srltmp = cnvs[i].srleft;
	bcf_update_info_int32(hdr, rec, "SRL", &srltmp, 1);
	int32_t srrtmp = cnvs[i].srright;
	bcf_update_info_int32(hdr, rec, "SRR", &srrtmp, 1);
	if (cnvs[i].window >= 0) {
	  int32_t wintmp = cnvs[i].window;
	  bcf_update_info_int32(hdr, rec, "WINDOW", &wintmp, 1);
	}
	if (cnvs[i].svcand) bcf_update_info_flag(hdr, rec, "SVCAND", NULL, 1);
	if ((cnvs[i].suppLoss >= 0) && (cnvs[i].suppGain >= 0)) {
	  int32_t supptmp = cnvs[i].suppLoss;
	  bcf_update_info_int32(hdr, rec, "SUPPLOSS", &supptmp, 1);
	  supptmp = cnvs[i].suppGain;
	  bcf_update_info_int32(hdr, rec, "SUPPGAIN", &supptmp, 1);
	}

	// Genotyping
	cnval[0] = absCN;
	cnrdval[0] = cnvs[i].cn;
	cnsdval[0] = cnvs[i].sd;
	gts[0] = bcf_gt_missing;
	gts[1] = bcf_gt_missing;
	// Somatic mode uses control ploidy
	int32_t qval = _computeCNLsBaf(c, cnvs[i], cnl, gqval, _refCN(c, cnvs[i].chr, _cnvMid(cnvs[i])));
	if (c.somatic) qval = std::max(qval, _bafQual(c, cnvs[i], _refCN(c, cnvs[i].chr, _cnvMid(cnvs[i]))));
	// Mappability-aware quality
	if (!c.somatic) {
	  double alpha = 0;
	  if ((cnvs[i].rdcnt > 0.1) && (cnvs[i].rdcnu >= 0)) {
	    alpha = 1.0 - cnvs[i].rdcnu / cnvs[i].rdcnt;
	    if (alpha < 0) alpha = 0;
	    if (alpha > 1) alpha = 1;
	  }
	  double relq = cnvs[i].mappable * (1.0 - cnvs[i].lowcomplex) * (1.0 - alpha);
	  if (relq < 0) relq = 0;
	  if (relq > 1) relq = 1;
	  qval = (int32_t) (qval * relq);
	}
	if (c.hasGenoFile) rec->qual = cnvs[i].qval;  // Leave site quality in genotyping mode
	else rec->qual = qval;
	// Filter DELs
	bool delReject = ((!c.somatic) && ((c.hasGenoFile) || (!cnvs[i].svcand)) && (cnvs[i].cn < (double) _refCN(c, cnvs[i].chr, _cnvMid(cnvs[i]))) && (cnvs[i].rdcnt >= 0) && (cnvs[i].rdcnt > c.cnvDelConfirm));
	tmpi = bcf_hdr_id2int(hdr, BCF_DT_ID, "PASS");
	if ((rec->qual < c.cnvMinQual) || (delReject)) tmpi = bcf_hdr_id2int(hdr, BCF_DT_ID, "LowQual");
	bcf_update_filter(hdr, rec, &tmpi, 1);

	if ((gqval[0] < c.cnvMinQual) || (delReject)) ftarr[0] = "LowQual";
	else ftarr[0] = "PASS";
	std::vector<const char*> strp(bcf_hdr_nsamples(hdr));
	std::transform(ftarr.begin(), ftarr.end(), strp.begin(), cstyle_str());	
	bcf_update_genotypes(hdr, rec, gts, bcf_hdr_nsamples(hdr) * 2);
	bcf_update_format_int32(hdr, rec, "CN", cnval, bcf_hdr_nsamples(hdr));
	bcf_update_format_float(hdr, rec, "CNL",  cnl, bcf_hdr_nsamples(hdr) * MAX_CN);
	bcf_update_format_int32(hdr, rec, "GQ", gqval, bcf_hdr_nsamples(hdr));
	bcf_update_format_string(hdr, rec, "FT", &strp[0], bcf_hdr_nsamples(hdr));
	bcf_update_format_float(hdr, rec, "RDCN",  cnrdval, bcf_hdr_nsamples(hdr));
	bcf_update_format_float(hdr, rec, "RDSD",  cnsdval, bcf_hdr_nsamples(hdr));
	if (c.hasSnvSites) {
	  float bafval = 0;
	  if (cnvs[i].baf >= 0) bafval = (float) cnvs[i].baf;
	  else bcf_float_set_missing(bafval);
	  int32_t nhetval = (cnvs[i].nhet >= 0) ? cnvs[i].nhet : bcf_int32_missing;
	  int32_t nsitesval = (cnvs[i].nsites >= 0) ? cnvs[i].nsites : bcf_int32_missing;
	  int32_t cnmaj = (cnvs[i].cnmajor >= 0) ? cnvs[i].cnmajor : bcf_int32_missing;
	  int32_t cnmin = (cnvs[i].cnminor >= 0) ? cnvs[i].cnminor : bcf_int32_missing;
	  bcf_update_format_float(hdr, rec, "BAF", &bafval, 1);
	  bcf_update_format_int32(hdr, rec, "NHET", &nhetval, 1);
	  bcf_update_format_int32(hdr, rec, "NSITES", &nsitesval, 1);
	  bcf_update_format_int32(hdr, rec, "CNMAJ", &cnmaj, 1);
	  bcf_update_format_int32(hdr, rec, "CNMIN", &cnmin, 1);
	}
	bcf_write1(fp, hdr, rec);
	bcf_clear1(rec);
      }
      bcf_destroy1(rec);
    
      // Clean-up
      free(gts);
      free(gqval);
      free(cnval);
      free(cnrdval);
      free(cnsdval);
      free(cnl);
    }

    // Close BAM file
    bam_hdr_destroy(bamhd);
    sam_close(samfile);
    
    // Close VCF file
    bcf_hdr_destroy(hdr);
    hts_close(fp);
    
    // Build index
    if (c.outfile.string() != "-") bcf_index_build(c.outfile.string().c_str(), 14);
  }
 

}

#endif
