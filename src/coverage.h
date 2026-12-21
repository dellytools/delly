#ifndef COVERAGE_H
#define COVERAGE_H

#include <boost/container/flat_set.hpp>
#include <boost/dynamic_bitset.hpp>
#include <boost/iostreams/stream.hpp>
#include <boost/iostreams/stream_buffer.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/zlib.hpp>
#include <boost/iostreams/filter/gzip.hpp>

#include <thread>
#include <mutex>
#include <future>
#include <queue>
#include <functional>
#include <condition_variable>
#include <unordered_map>
#include <unordered_set>
#include <memory>
#include <atomic>

#include <htslib/sam.h>

#include "tags.h"
#include "svanno.h"
#include "util.h"
#include "msa.h"
#include "split.h"


namespace torali {

  struct SpanPoint {
    int32_t bppos;
    int32_t svt;
    uint32_t id;
    int32_t chr2;
    int32_t otherBppos;

    SpanPoint() : bppos(0), svt(0), id(0), chr2(0), otherBppos(0) {}
    explicit SpanPoint(int32_t const bp) : bppos(bp), svt(0), id(0), chr2(0), otherBppos(0) {}
    SpanPoint(int32_t const bp, int32_t const s, uint32_t const identifier, int32_t const tid, int32_t const obp) : bppos(bp), svt(s), id(identifier), chr2(tid), otherBppos(obp) {}

    bool operator<(const SpanPoint& s2) const {
      return (bppos < s2.bppos);
    }
  };
  
  struct BpRegion {
    int32_t regionStart;
    int32_t regionEnd;
    int32_t bppos;
    int32_t homLeft;
    int32_t homRight;
    int32_t svt;
    uint32_t id;
    uint8_t bpPoint;
    
    BpRegion() : regionStart(0), regionEnd(0), bppos(0), homLeft(0), homRight(0), svt(0), id(0), bpPoint(0) {}
    explicit BpRegion(int32_t bp) : regionStart(0), regionEnd(0), bppos(bp), homLeft(0), homRight(0), svt(0), id(0), bpPoint(0) {}
    BpRegion(int32_t rs, int32_t re, int32_t bpos, int32_t hl, int32_t hr, int32_t s, uint32_t identifier, uint8_t bpp) : regionStart(rs), regionEnd(re), bppos(bpos), homLeft(hl), homRight(hr), svt(s), id(identifier), bpPoint(bpp) {}

    bool operator<(const BpRegion& s2) const {
      return (bppos < s2.bppos);
    }
  };

  struct SpanningCount {
    std::vector<uint8_t> ref;
    std::vector<uint8_t> alt;
  };

  
  struct JunctionCount {
    std::vector<uint8_t> ref;
    std::vector<uint8_t> alt;
    std::vector<uint8_t> hp1ref;
    std::vector<uint8_t> hp1alt;
    std::vector<uint8_t> hp2ref;
    std::vector<uint8_t> hp2alt;
    int32_t ps;  // -1 unphased
    float gl[3];
    int32_t locusGq;
    int8_t locusGt;
    bool joint;

    JunctionCount() : ps(-1), locusGq(0), locusGt(-1), joint(false) {
      gl[0] = 0;
      gl[1] = 0;
      gl[2] = 0;
    }
  };

  struct AlignJob {
    std::string consProbe;
    std::string refProbe;
    std::string sequence;
    uint32_t fileIndex;
    uint32_t svId;
    uint8_t qual;

    AlignJob(std::string const& cons, std::string const& ref, std::string const& seq, uint32_t const f, uint32_t const s, uint8_t const q) : consProbe(cons), refProbe(ref), sequence(seq), fileIndex(f), svId(s), qual(q) {}
  };

  struct AlignResult {
    uint32_t fileIndex;
    uint32_t svId;
    char type; // 'R' ref, 'A' alt, 'N' none
    uint8_t qual;

    AlignResult() : fileIndex(0), svId(0), type('N'), qual(0) {}
  };

  template<typename TConfig>
  inline double
  _editDistanceHW(TConfig const& c, std::string const& query, std::string const& target, int32_t& editDist) {
    double score = 0;
    editDist = (int32_t) query.size();
    EdlibAlignResult align = edlibAlign(query.c_str(), query.size(), target.c_str(), target.size(), edlibNewAlignConfig(2 * c.flankQuality * query.size(), EDLIB_MODE_HW, EDLIB_TASK_DISTANCE, NULL, 0));
    if (align.editDistance != -1) {
      score = ((1.0 - c.flankQuality) * (double) query.size()) / (double) (align.editDistance + 1);
      editDist = align.editDistance;
    }
    edlibFreeAlignResult(align);
    return score;
  }

  // Edit-distance GQ
  template<typename TConfig>
  inline uint8_t
  _editDistGenoQual(TConfig const& c, int32_t const refED, int32_t const altED, uint8_t const readQual) {
    int32_t delta = refED - altED;
    int32_t adelta = (delta < 0) ? -delta : delta;
    double w = std::log10((double) c.flankQuality / (double) (1.0 - c.flankQuality));
    double ex = (double) adelta * w;
    if (ex > 4.0) ex = 4.0;
    uint32_t mq = (uint32_t) (10.0 * std::log10(1.0 + std::pow(10.0, ex)));
    if (mq > (uint32_t) c.genoCap) mq = (uint32_t) c.genoCap;
    return (uint8_t) std::min(mq, (uint32_t) readQual);
  }

  template<typename TPos>
  inline int32_t
  _cutRefStart(TPos const rStart, TPos const rEnd, TPos const offset, unsigned int bpPoint, int32_t const svt) {
    if (_translocation(svt)) {
      uint8_t ct = _getSpanOrientation(svt);
      if (ct == 3) {
	if (!bpPoint) return rEnd - offset;
	else return rStart - offset;
      } else {
	if (bpPoint) return rEnd - offset;
	else return rStart - offset;
      }
    } else {
      if (svt == 3) {
	if (!bpPoint) return rEnd - offset;
	else return rStart - offset;
      } else {
	if (bpPoint) return rEnd - offset;
	else return rStart - offset;
      }
    }
  }

  template<typename TPos>
  inline int32_t
  _cutRefEnd(TPos const rStart, TPos const rEnd, TPos const offset, unsigned int bpPoint, int32_t const svt) {
    if (_translocation(svt)) {
      uint8_t ct = _getSpanOrientation(svt);
      if (ct == 3) {
	if (!bpPoint) return rEnd + offset;
	else return rStart + offset;
      } else {
	if (bpPoint) return rEnd + offset;
	else return rStart + offset;
      }
    } else {
      if (svt == 3) {
	if (!bpPoint) return rEnd + offset;
	else return rStart + offset;
      } else {
	if (bpPoint) return rEnd + offset;
	else return rStart + offset;
      }
    }
  }

  
  template<typename TConfig, typename TSVs, typename TBreakProbes, typename TGenomicBpRegion>
  inline void
  _generateProbes(TConfig const& c, bam_hdr_t* hdr, TSVs& svs, TBreakProbes& refProbeArr, TBreakProbes& consProbeArr, TGenomicBpRegion& bpRegion, std::vector<bool>& svOnChr) {
    typedef typename TBreakProbes::value_type TProbes;

    // Preprocess REF and ALT
    boost::posix_time::ptime noww = boost::posix_time::second_clock::local_time();
    std::cerr << '[' << boost::posix_time::to_simple_string(noww) << "] " << "Generate REF and ALT probes" << std::endl;

    TProbes refProbes(svs.size());
    faidx_t* fai = fai_load(c.genome.string().c_str());

    // Multi-threaded
    uint32_t pgThreads = std::min(c.maxThreads, (uint32_t) 4);
    ThreadPool pool(pgThreads);
    std::mutex bpMutex;
    for(int32_t refIndex=0; refIndex < (int32_t) hdr->n_targets; ++refIndex) {
      // Collect SVs touching this chromosome
      std::vector<typename TSVs::iterator> chrSVs;
      for(typename TSVs::iterator itSV = svs.begin(); itSV != svs.end(); ++itSV) {
        if ((itSV->chr == refIndex) || (itSV->chr2 == refIndex)) {
	  chrSVs.push_back(itSV);
	  svOnChr[refIndex] = true;
	}
      }
      if (chrSVs.empty()) continue;

      // Load reference sequence
      int32_t seqlen = -1;
      std::string tname(hdr->target_name[refIndex]);
      char* seq = faidx_fetch_seq(fai, tname.c_str(), 0, hdr->target_len[refIndex], &seqlen);

      // SV probe generation
      std::atomic<std::size_t> next(0);
      std::vector<std::future<void> > futures;
      futures.reserve(pgThreads);
      for(uint32_t t = 0; t < pgThreads; ++t) {
        futures.push_back(pool.enqueue([&, seq, refIndex]() {
          for(;;) {
            std::size_t si = next.fetch_add(1, std::memory_order_relaxed);
            if (si >= chrSVs.size()) break;
            typename TSVs::iterator itSV = chrSVs[si];

            // Set tag alleles and SV subtype
            if (itSV->chr == refIndex) {
              if (itSV->alleles.empty()) itSV->alleles = _addAlleles(_refAnchor(seq, itSV->svStart, hdr->target_len[refIndex]), std::string(hdr->target_name[itSV->chr2]), *itSV, itSV->svt);
              if (!_translocation(itSV->svt)) annotateSV(c, hdr, seq, *itSV);
            }
            if (!itSV->precise) continue;

            // Reference sequence for the second (translocation) breakpoint
            if ((itSV->chr != itSV->chr2) && (itSV->chr2 == refIndex)) {
              Breakpoint bp(*itSV);
              _initBreakpoint(hdr, bp, (int32_t) itSV->consensus.size(), itSV->svt);
              refProbes[itSV->id] = _getSVRef(c, seq, bp, refIndex, itSV->svt);
            }
            if (itSV->chr == refIndex) {
              Breakpoint bp(*itSV);
              if (_translocation(itSV->svt)) bp.part1 = refProbes[itSV->id];
              if (itSV->svt == 4) {
                int32_t bufferSpace = std::max((int32_t) ((itSV->consensus.size() - itSV->insLen) / 3), c.minimumFlankSize);
                _initBreakpoint(hdr, bp, bufferSpace, itSV->svt);
              } else _initBreakpoint(hdr, bp, (int32_t) itSV->consensus.size(), itSV->svt);
              std::string svRefStr = _getSVRef(c, seq, bp, refIndex, itSV->svt);

              typedef boost::multi_array<char, 2> TAlign;
              TAlign align;
              if (!_consRefAlignment(itSV->consensus, svRefStr, align, itSV->svt)) continue;
              AlignDescriptor ad;
              if (!_findSplit(c, itSV->consensus, svRefStr, align, ad, itSV->svt)) continue;

              for (unsigned int bpPoint = 0; bpPoint<2; ++bpPoint) {
                int32_t regionChr, regionStart, regionEnd, cutConsStart, cutConsEnd, cutRefStart, cutRefEnd, bppos;
                if (bpPoint) {
                  regionChr = itSV->chr2;
                  regionStart = std::max(0, itSV->svEnd - c.minimumFlankSize);
                  regionEnd = std::min((uint32_t) (itSV->svEnd + c.minimumFlankSize), hdr->target_len[itSV->chr2]);
                  cutConsStart = ad.cEnd - ad.homLeft - c.minimumFlankSize;
                  cutConsEnd = ad.cEnd + ad.homRight + c.minimumFlankSize;
                  cutRefStart = _cutRefStart(ad.rStart, ad.rEnd, ad.homLeft + c.minimumFlankSize, bpPoint, itSV->svt);
                  cutRefEnd = _cutRefEnd(ad.rStart, ad.rEnd, ad.homRight + c.minimumFlankSize, bpPoint, itSV->svt);
                  bppos = itSV->svEnd;
                } else {
                  regionChr = itSV->chr;
                  regionStart = std::max(0, itSV->svStart - c.minimumFlankSize);
                  regionEnd = std::min((uint32_t) (itSV->svStart + c.minimumFlankSize), hdr->target_len[itSV->chr]);
                  cutConsStart = ad.cStart - ad.homLeft - c.minimumFlankSize;
                  cutConsEnd = ad.cStart + ad.homRight + c.minimumFlankSize;
                  cutRefStart = _cutRefStart(ad.rStart, ad.rEnd, ad.homLeft + c.minimumFlankSize, bpPoint, itSV->svt);
                  cutRefEnd = _cutRefEnd(ad.rStart, ad.rEnd, ad.homRight + c.minimumFlankSize, bpPoint, itSV->svt);
                  bppos = itSV->svStart;
                }
                consProbeArr[bpPoint][itSV->id] = itSV->consensus.substr(cutConsStart, (cutConsEnd - cutConsStart));
                refProbeArr[bpPoint][itSV->id] = svRefStr.substr(cutRefStart, (cutRefEnd - cutRefStart));
                {
                  std::lock_guard<std::mutex> bpLock(bpMutex);
                  bpRegion[regionChr].push_back(BpRegion(regionStart, regionEnd, bppos, ad.homLeft, ad.homRight, itSV->svt, itSV->id, bpPoint));
                }
              }
            }
          }
        }));
      }
      for(auto& fut : futures) fut.get();
      free(seq);
    }
    // Clean-up
    fai_destroy(fai);
    for(int32_t refIndex=0; refIndex < (int32_t) hdr->n_targets; ++refIndex) {
      // Sort breakpoint regions
      std::sort(bpRegion[refIndex].begin(), bpRegion[refIndex].end());
    }
  }

  template<typename TConfig, typename TSampleLibrary, typename TSVs, typename TCoverageCount, typename TCountMap, typename TSpanMap>
  inline void
  annotateCoverage(TConfig& c, TSampleLibrary& sampleLib, TSVs& svs, TCoverageCount& covCount, TCountMap& countMap, TSpanMap& spanMap)
  {
    typedef typename TSpanMap::value_type::value_type TSpanPair;
    typedef typename TCountMap::value_type::value_type TCountPair;
    uint32_t batchSize = 131072 * c.maxThreads;

    // Open file handles
    typedef std::vector<samFile*> TSamFile;
    typedef std::vector<hts_idx_t*> TIndex;
    typedef std::vector<bam_hdr_t*> THeader;
    TSamFile samfile(c.files.size());
    TIndex idx(c.files.size());
    THeader hdr(c.files.size());
    int32_t totalTarget = 0;
    for(unsigned int file_c = 0; file_c < c.files.size(); ++file_c) {
      samfile[file_c] = sam_open(c.files[file_c].string().c_str(), "r");
      hts_set_fai_filename(samfile[file_c], c.genome.string().c_str());
      hts_set_opt(samfile[file_c], CRAM_OPT_REQUIRED_FIELDS, SAM_FLAG | SAM_RNAME | SAM_POS | SAM_MAPQ | SAM_CIGAR | SAM_RNEXT | SAM_PNEXT | SAM_TLEN | SAM_SEQ | SAM_QNAME);
      idx[file_c] = sam_index_load(samfile[file_c], c.files[file_c].string().c_str());
      hdr[file_c] = sam_hdr_read(samfile[file_c]);
      totalTarget += hdr[file_c]->n_targets;
    }

    // Initialize coverage count maps
    covCount.resize(c.files.size());
    countMap.resize(c.files.size());
    spanMap.resize(c.files.size());
    for(uint32_t file_c = 0; file_c < c.files.size(); ++file_c) {
      covCount[file_c].resize(svs.size());
      countMap[file_c].resize(svs.size(), TCountPair());
      spanMap[file_c].resize(svs.size(), TSpanPair());
    }

    // Reference and consensus probes
    typedef std::vector<std::string> TProbes;
    typedef std::vector<TProbes> TBreakProbes;
    TBreakProbes refProbeArr(2, TProbes()); // Left and right breakpoint
    TBreakProbes consProbeArr(2, TProbes()); // Left and right breakpoint
    for(uint32_t k = 0; k < 2; ++k) {
      refProbeArr[k].resize(svs.size());
      consProbeArr[k].resize(svs.size());
    }
    typedef std::vector<BpRegion> TBpRegion;
    typedef std::vector<TBpRegion> TGenomicBpRegion;
    TGenomicBpRegion bpRegion(hdr[0]->n_targets, TBpRegion());
    std::vector<bool> svOnChr(hdr[0]->n_targets, false);
    
    // Generate probes
    _generateProbes(c, hdr[0], svs, refProbeArr, consProbeArr, bpRegion, svOnChr);
  
    // Debug
    //for(uint32_t k = 0; k < 2; ++k) {
    //for(uint32_t i = 0; i < svs.size(); ++i) {
    //std::cerr << k << ',' << i << ',' << refProbeArr[k][i] << ',' << consProbeArr[k][i] << std::endl;
    //}
    //}
    
    // Iterate all samples
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    std::cerr << '[' << boost::posix_time::to_simple_string(now) << "] " << "SV annotation" << std::endl;

    typedef std::vector<uint32_t> TRefAlignCount;
    typedef std::vector<TRefAlignCount> TFileRefAlignCount;
    TFileRefAlignCount refAlignedReadCount(c.files.size(), TRefAlignCount());
    TFileRefAlignCount refAlignedSpanCount(c.files.size(), TRefAlignCount());
    for(unsigned int file_c = 0; file_c < c.files.size(); ++file_c) {
      refAlignedReadCount[file_c].resize(svs.size(), 0);
      refAlignedSpanCount[file_c].resize(svs.size(), 0);
    }

    // Dump file
    boost::iostreams::filtering_ostream dumpOut;
    if (c.hasDumpFile) {
      dumpOut.push(boost::iostreams::gzip_compressor());
      dumpOut.push(boost::iostreams::file_sink(c.dumpfile.string(), std::ios_base::out | std::ios_base::binary));
      dumpOut << "#svid\tbam\tqname\tchr\tpos\tmatechr\tmatepos\tmapq\ttype" << std::endl;
    }

    // Thread pool for alignments
    ThreadPool pool(c.maxThreads);
    for(unsigned int file_c = 0; file_c < c.files.size(); ++file_c) {
      // Pair clip and qualities
      typedef boost::unordered_map<std::size_t, std::pair<bool, uint8_t>> TClipQual;
      TClipQual cliptra;
      
      // Iterate chromosomes
      for(int32_t refIndex=0; refIndex < (int32_t) hdr[file_c]->n_targets; ++refIndex) {
	TClipQual clip;
      
	// Any SV breakpoints on this chromosome?
	if (!svOnChr[refIndex]) continue;

	// Check we have mapped reads on this chromosome
	bool nodata = true;
	std::string suffix("cram");
	std::string str(c.files[file_c].string());
	if ((str.size() >= suffix.size()) && (str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0)) nodata = false;
	uint64_t mapped = 0;
	uint64_t unmapped = 0;
	hts_idx_get_stat(idx[file_c], refIndex, &mapped, &unmapped);
	if (mapped) nodata = false;
	if (nodata) continue;
	
	// Coverage track
	typedef uint16_t TCount;
	uint32_t maxCoverage = std::numeric_limits<TCount>::max();
	typedef std::vector<TCount> TCoverage;
	TCoverage covFragment(hdr[file_c]->target_len[refIndex], 0);
	TCoverage covBases(hdr[file_c]->target_len[refIndex], 0);
	
	// Flag breakpoint regions
	typedef boost::dynamic_bitset<> TBitSet;
	TBitSet bpOccupied(hdr[file_c]->target_len[refIndex]);
	for(uint32_t i = 0; i < bpRegion[refIndex].size(); ++i) {
	  for(int32_t k = bpRegion[refIndex][i].regionStart; k < bpRegion[refIndex][i].regionEnd; ++k) {
	    bpOccupied[k] = 1;
	  }
	}
	
	// Flag spanning breakpoints
	typedef std::vector<SpanPoint> TSpanPoint;
	TSpanPoint spanPoint;
	typedef boost::dynamic_bitset<> TBitSet;
	TBitSet spanBp(hdr[file_c]->target_len[refIndex]);
	for(typename TSVs::iterator itSV = svs.begin(); itSV != svs.end(); ++itSV) {
	  if (itSV->peSupport == 0) continue;
	  if ((itSV->chr == refIndex) && (itSV->svStart < (int32_t) hdr[file_c]->target_len[refIndex])) {
	    spanBp[itSV->svStart] = 1;
	    spanPoint.push_back(SpanPoint(itSV->svStart, itSV->svt, itSV->id, itSV->chr2, itSV->svEnd));
	  }
	  if ((itSV->chr2 == refIndex) && (itSV->svEnd < (int32_t) hdr[file_c]->target_len[refIndex])) {
	    spanBp[itSV->svEnd] = 1;
	    spanPoint.push_back(SpanPoint(itSV->svEnd, itSV->svt, itSV->id, itSV->chr, itSV->svStart));
	  }
	}
	std::sort(spanPoint.begin(), spanPoint.end());
      
	// Count reads
	hts_itr_t* iter = sam_itr_queryi(idx[file_c], refIndex, 0, hdr[file_c]->target_len[refIndex]);
	bam1_t* rec = bam_init1();
	int32_t lastAlignedPos = 0;
	std::unordered_set<std::size_t> lastAlignedPosReads;

	// Job processing for multi-threading
	std::vector<AlignJob> jobBuf;
	jobBuf.reserve(batchSize);
	auto process_batch = [&](std::vector<AlignJob> &jobs) {
	  if (jobs.empty()) return;
	  const std::size_t J = jobs.size();
	  std::vector<AlignResult> results(J, AlignResult());
	  std::atomic<std::size_t> next(0);
	  std::vector<std::future<void>> futures;
	  futures.reserve(c.maxThreads);
	  for (unsigned int t = 0; t < c.maxThreads; ++t) {
	    futures.push_back(pool.enqueue([&]() {
	      for(;;) {
		std::size_t i = next.fetch_add(1, std::memory_order_relaxed);
		if (i >= J) break;
		AlignJob &job = jobs[i];
		int32_t altED = 0;
		int32_t refED = 0;
		double scoreAlt = _editDistanceHW(c, job.consProbe, job.sequence, altED);
		double scoreRef = _editDistanceHW(c, job.refProbe, job.sequence, refED);
		if ((scoreRef > 0.7) || (scoreAlt > 0.7)) {
		  results[i].svId = job.svId;
		  results[i].fileIndex = job.fileIndex;
		  uint8_t q = _editDistGenoQual(c, refED, altED, job.qual);
		  if (scoreRef > scoreAlt) {
		    results[i].type = 'R';
		    results[i].qual = q;
		  } else {
		    results[i].type = 'A';
		    results[i].qual = q;
		  }
		}
	      }
	    }));
	  }
	  for (auto &f : futures) f.get();
	  // Merge results
	  for(std::size_t i = 0; i < J; ++i) {
	    AlignResult &ar = results[i];
	    if (ar.type == 'N') continue;
	    if ((countMap[ar.fileIndex][ar.svId].ref.size() + countMap[ar.fileIndex][ar.svId].alt.size()) >= c.maxGenoReadCount) continue;
	    if (ar.type == 'A') countMap[ar.fileIndex][ar.svId].alt.push_back(ar.qual);
	    else if (ar.type == 'R') {
	      if (++refAlignedReadCount[ar.fileIndex][ar.svId] % 2) {
		countMap[ar.fileIndex][ar.svId].ref.push_back(ar.qual);
	      }
	    }
	  }
	};

	while (sam_itr_next(samfile[file_c], iter, rec) >= 0) {
	  if (rec->core.flag & (BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FMUNMAP)) continue;
	  if (rec->core.qual < c.minGenoQual) continue;
	  
	  // Count aligned basepair (small InDels)
	  {
	    uint32_t rp = 0; // reference pointer
	    const uint32_t* cigar = bam_get_cigar(rec);
	    for (std::size_t i = 0; i < rec->core.n_cigar; ++i) {
	      if (bam_cigar_op(cigar[i]) == BAM_CMATCH) {
		for(std::size_t k = 0; k<bam_cigar_oplen(cigar[i]);++k) {
		  if ((rec->core.pos + rp < hdr[file_c]->target_len[refIndex]) && (covBases[rec->core.pos + rp] < maxCoverage - 1)) ++covBases[rec->core.pos + rp];
		  ++rp;
		}
	      } else if (bam_cigar_op(cigar[i]) == BAM_CDEL) {
		rp += bam_cigar_oplen(cigar[i]);
	      } else if (bam_cigar_op(cigar[i]) == BAM_CREF_SKIP) {
		rp += bam_cigar_oplen(cigar[i]);
	      }
	    }
	  }
	  
	  // Any (leading) soft clip
	  bool hasSoftClip = false;
	  bool hasClip = false;
	  int32_t leadingSC = 0;
	  const uint32_t* cigar = bam_get_cigar(rec);
	  for (std::size_t i = 0; i < rec->core.n_cigar; ++i) {
	    if (bam_cigar_op(cigar[i]) == BAM_CSOFT_CLIP) {
	      hasClip = true;
	      hasSoftClip = true;
	      if (i == 0) leadingSC = bam_cigar_oplen(cigar[i]);
	    } else if (bam_cigar_op(cigar[i]) == BAM_CHARD_CLIP) hasClip = true;
	  }
	  
	  // Check read length for junction annotation
	  if (rec->core.l_qseq >= (2 * c.minimumFlankSize)) {
	    bool bpvalid = false;
	    int32_t rbegin = std::max(0, (int32_t) rec->core.pos - leadingSC);
	    for(int32_t k = rbegin; ((k < (rec->core.pos + rec->core.l_qseq)) && (k < (int32_t) hdr[file_c]->target_len[refIndex])); ++k) {
	      if (bpOccupied[k]) {
		bpvalid = true;
		break;
	      }
	    }
	    if (bpvalid) {
	      // Fetch all relevant SVs
	      typename TBpRegion::iterator itBp = std::lower_bound(bpRegion[refIndex].begin(), bpRegion[refIndex].end(), BpRegion(rbegin));
	      for(; ((itBp != bpRegion[refIndex].end()) && (rec->core.pos + rec->core.l_qseq >= itBp->bppos)); ++itBp) {
		if ((countMap[file_c][itBp->id].ref.size() + countMap[file_c][itBp->id].alt.size()) >= c.maxGenoReadCount) continue;
		// Read spans breakpoint?
		if ((hasSoftClip) || ((!hasClip) && (rec->core.pos + c.minimumFlankSize + itBp->homLeft <= itBp->bppos) &&  (rec->core.pos + rec->core.l_qseq >= itBp->bppos + c.minimumFlankSize + itBp->homRight))) {
		  std::string consProbe = consProbeArr[itBp->bpPoint][itBp->id];
		  std::string refProbe = refProbeArr[itBp->bpPoint][itBp->id];
		  
		  // Get sequence
		  std::string sequence;
		  sequence.resize(rec->core.l_qseq);
		  const uint8_t* seqptr = bam_get_seq(rec);
		  for (int i = 0; i < rec->core.l_qseq; ++i) sequence[i] = "=ACMGRSVTWYHKDBN"[bam_seqi(seqptr, i)];
		  _adjustOrientation(sequence, itBp->bpPoint, itBp->svt);

		  // No multi-threading
		  if (c.hasDumpFile) {
		    int32_t altED = 0, refED = 0;
		    double scoreAlt = _editDistanceHW(c, consProbe, sequence, altED);
		    double scoreRef = _editDistanceHW(c, refProbe, sequence, refED);
		    if ((scoreRef > 0.7) || (scoreAlt > 0.7)) {
		      uint8_t q = _editDistGenoQual(c, refED, altED, rec->core.qual);
		      if (scoreRef > scoreAlt) {
			// Account for reference bias
			if (++refAlignedReadCount[file_c][itBp->id] % 2) {
			  countMap[file_c][itBp->id].ref.push_back(q);
			}
		      } else {
			countMap[file_c][itBp->id].alt.push_back(q);

			std::string svid(_addID(itBp->svt));
			std::string padNumber = boost::lexical_cast<std::string>(itBp->id);
			padNumber.insert(padNumber.begin(), 8 - padNumber.length(), '0');
			svid += padNumber;
			dumpOut << svid << "\t" << c.files[file_c].string() << "\t" << bam_get_qname(rec) << "\t" << hdr[file_c]->target_name[rec->core.tid] << "\t" << rec->core.pos << "\t" << hdr[file_c]->target_name[rec->core.mtid] << "\t" << rec->core.mpos << "\t" << (int32_t) rec->core.qual << "\tSR" << std::endl;
		      }
		    }
		  } else {
		    // Multi-threading
		    jobBuf.push_back(AlignJob(consProbe, refProbe, sequence, file_c, itBp->id, rec->core.qual));
		    if (jobBuf.size() >= batchSize) {
		      process_batch(jobBuf);
		      jobBuf.clear();
		    }
		  }
		}
	      }
	    }
	  }

	  // Read-count and spanning annotation
	  if ((!(rec->core.flag & BAM_FPAIRED)) || (!svOnChr[rec->core.mtid])) continue;

	  // Clean-up the read store for identical alignment positions
	  if (rec->core.pos > lastAlignedPos) {
	    lastAlignedPosReads.clear();
	    lastAlignedPos = rec->core.pos;
	  }

	  if (_firstPairObs(rec, lastAlignedPosReads)) {
	    // First read
	    if ((rec->core.tid == rec->core.mtid) && (rec->core.pos == rec->core.mpos)) lastAlignedPosReads.insert(hash_string(bam_get_qname(rec)));
	    std::size_t hv = hash_pair(rec);
	    if (rec->core.tid == rec->core.mtid) clip[hv] = std::make_pair(hasSoftClip, rec->core.qual);
	    else cliptra[hv] = std::make_pair(hasSoftClip, rec->core.qual);
	  } else {
	    // Second read
	    std::size_t hv = hash_pair_mate(rec);
	    uint8_t pairQuality = 0;
	    bool pairClip = false;
	    if (rec->core.tid == rec->core.mtid) {
	      auto itCM = clip.find(hv); 
	      if (itCM == clip.end()) continue; // Mate discarded
	      pairQuality = std::min((uint8_t) itCM->second.second, (uint8_t) rec->core.qual);
	      if ((itCM->second.first) || (hasSoftClip)) pairClip = true;
	      clip.erase(itCM);
	    } else {
	      auto itCM = cliptra.find(hv); 
	      if (itCM == cliptra.end()) continue; // Mate discarded
	      pairQuality = std::min((uint8_t) itCM->second.second, (uint8_t) rec->core.qual);
	      if ((itCM->second.first) || (hasSoftClip)) pairClip = true;
	      cliptra.erase(itCM);
	    }

	    // Pair quality
	    if (pairQuality < c.minGenoQual) continue; // Low quality pair
	    
	    // Read-depth fragment counting
	    if (rec->core.tid == rec->core.mtid) {
	      // Count mid point (fragment counting)
	      int32_t midPoint = rec->core.pos + halfAlignmentLength(rec);
	      if ((midPoint < (int32_t) hdr[file_c]->target_len[refIndex]) && (covFragment[midPoint] < maxCoverage - 1)) ++covFragment[midPoint];
	    }

	    // Spanning counting
	    int32_t outerISize = 0;
	    if (rec->core.pos < rec->core.mpos) outerISize = rec->core.mpos + rec->core.l_qseq - rec->core.pos;
	    else outerISize = rec->core.pos + rec->core.l_qseq - rec->core.mpos;
	    
	    // Get the library information
	    if (sampleLib[file_c].median == 0) continue; // Single-end library or non-valid library

	    // Normal spanning pair
	    if ((!pairClip) && (getSVType(rec) == 2) && (outerISize >= sampleLib[file_c].minNormalISize) && (outerISize <= sampleLib[file_c].maxNormalISize) && (rec->core.tid==rec->core.mtid)) {
	      // Take X% of the outerisize as the spanned interval
	      int32_t spanlen = 0.8 * outerISize;
	      int32_t pbegin = std::min((int32_t) rec->core.pos, (int32_t) rec->core.mpos);
	      int32_t st = pbegin + (outerISize - spanlen) / 2;
	      bool spanvalid = false;
	      for(int32_t i = st; ((i < (st + spanlen)) &&  (i < (int32_t) hdr[file_c]->target_len[refIndex])); ++i) {
		if (spanBp[i]) {
		  spanvalid = true;
		  break;
		}
	      }
	      if (spanvalid) {
		// Fetch all relevant SVs
		typename TSpanPoint::iterator itSpan = std::lower_bound(spanPoint.begin(), spanPoint.end(), SpanPoint(st));
		for(; ((itSpan != spanPoint.end()) && (st + spanlen >= itSpan->bppos)); ++itSpan) {
		  // Account for reference bias
		  if (++refAlignedSpanCount[file_c][itSpan->id] % 2) {
		    spanMap[file_c][itSpan->id].ref.push_back(pairQuality);
		  }
		}
	      }
	    }
	    
	    // Abnormal spanning coverage
	    if ((getSVType(rec) != 2) || (outerISize < sampleLib[file_c].minNormalISize) || (outerISize > sampleLib[file_c].maxNormalISize) || (rec->core.tid!=rec->core.mtid)) {
	      // SV type
	      int32_t svt = _isizeMappingPos(rec, sampleLib[file_c].maxISizeCutoff);
	      if (svt == -1) continue;
	      
	      // Spanning a breakpoint?
	      bool spanvalid = false;
	      int32_t pbegin = rec->core.pos;
	      int32_t pend = std::min((int32_t) rec->core.pos + sampleLib[file_c].maxNormalISize, (int32_t) hdr[file_c]->target_len[refIndex]);
	      if (rec->core.flag & BAM_FREVERSE) {
		pbegin = std::max(0, (int32_t) rec->core.pos + rec->core.l_qseq - sampleLib[file_c].maxNormalISize);
		pend = std::min((int32_t) rec->core.pos + rec->core.l_qseq, (int32_t) hdr[file_c]->target_len[refIndex]);
	      }
	      for(int32_t i = pbegin; i < pend; ++i) {
		if (spanBp[i]) {
		  spanvalid = true;
		  break;
		}
	      }
	      if (spanvalid) {
		// Fetch all relevant SVs
		typename TSpanPoint::iterator itSpan = std::lower_bound(spanPoint.begin(), spanPoint.end(), SpanPoint(pbegin));
		for(; ((itSpan != spanPoint.end()) && (pend >= itSpan->bppos)); ++itSpan) {
		  if (svt == itSpan->svt) {
		    // Make sure, mate is correct
		    if (rec->core.mtid == itSpan->chr2) {
		      if (std::abs((int32_t) rec->core.mpos - itSpan->otherBppos) < sampleLib[file_c].maxNormalISize) {
			if (c.hasDumpFile) {
			  std::string svid(_addID(itSpan->svt));
			  std::string padNumber = boost::lexical_cast<std::string>(itSpan->id);
			  padNumber.insert(padNumber.begin(), 8 - padNumber.length(), '0');
			  svid += padNumber;
			  dumpOut << svid << "\t" << c.files[file_c].string() << "\t" << bam_get_qname(rec) << "\t" << hdr[file_c]->target_name[rec->core.tid] << "\t" << rec->core.pos << "\t" << hdr[file_c]->target_name[rec->core.mtid] << "\t" << rec->core.mpos << "\t" << (int32_t) rec->core.qual << "\tPE" << std::endl;
			}
			spanMap[file_c][itSpan->id].alt.push_back(pairQuality);
		      }
		    }
		  }
		}
	      }
	    }
	  }
	}
	// After finishing reading this interval, flush any remaining jobs
	if (!jobBuf.empty()) {
	  process_batch(jobBuf);
	  jobBuf.clear();
	}

	// Clean-up
	bam_destroy1(rec);
	hts_itr_destroy(iter);
	clip.clear();
	
	// Block prefix sums of the coverage tracks
	uint32_t const covBlock = 1024;
	uint32_t const chrLen = hdr[file_c]->target_len[refIndex];
	std::vector<uint64_t> preFragment(chrLen / covBlock + 2, 0);
	std::vector<uint64_t> preBases(chrLen / covBlock + 2, 0);
	for(uint32_t k = 0; k < chrLen; ++k) {
	  preFragment[k / covBlock + 1] += covFragment[k];
	  preBases[k / covBlock + 1] += covBases[k];
	}
	for(uint32_t b = 1; b < preFragment.size(); ++b) {
	  preFragment[b] += preFragment[b - 1];
	  preBases[b] += preBases[b - 1];
	}
	auto rangeSum = [&](bool const useBases, uint32_t const start, uint32_t const endIn) {
	  TCoverage const& cov = (useBases) ? covBases : covFragment;
	  std::vector<uint64_t> const& pre = (useBases) ? preBases : preFragment;
	  uint32_t const end = std::min(endIn, chrLen);
	  uint64_t sum = 0;
	  if (start >= end) return (int64_t) sum;
	  uint32_t const bs = (start + covBlock - 1) / covBlock;
	  uint32_t const be = end / covBlock;
	  if (bs >= be) {
	    for(uint32_t k = start; k < end; ++k) sum += cov[k];
	  } else {
	    for(uint32_t k = start; k < bs * covBlock; ++k) sum += cov[k];
	    sum += pre[be] - pre[bs];
	    for(uint32_t k = be * covBlock; k < end; ++k) sum += cov[k];
	  }
	  return (int64_t) sum;
	};

	// Assign fragment and base counts to SVs
	for(uint32_t i = 0; i < svs.size(); ++i) {
	  if (svs[i].chr == refIndex) {
	    // Small or large SV
	    bool smallSV = false;
	    int32_t halfSize = (svs[i].svEnd - svs[i].svStart)/2;
	    if ((_translocation(svs[i].svt)) || (svs[i].svt == 4)) {
	      halfSize = 500;
	      smallSV = true;
	    } else {
	      if ((svs[i].svEnd - svs[i].svStart) <= c.indelsize) smallSV = true;
	    }

	    // Left region
	    int32_t lstart = std::max(svs[i].svStart - halfSize, 0);
	    int32_t lend = svs[i].svStart;
	    int64_t covbase = 0;
	    covbase = rangeSum(smallSV, (uint32_t) lstart, (uint32_t) lend);
	    covCount[file_c][svs[i].id].leftRC = covbase;

	    // Actual SV
	    covbase = 0;
	    int32_t mstart = svs[i].svStart;
	    int32_t mend = svs[i].svEnd;
	    if ((_translocation(svs[i].svt)) || (svs[i].svt == 4)) {
	      mstart = std::max(svs[i].svStart - halfSize, 0);
	      mend = std::min(svs[i].svStart + halfSize, (int32_t) hdr[0]->target_len[refIndex]);
	    }
	    covbase = rangeSum(smallSV, (uint32_t) mstart, (uint32_t) mend);
	    covCount[file_c][svs[i].id].rc = covbase;

	    // Right region
	    covbase = 0;
	    int32_t rstart = svs[i].svEnd;
	    int32_t rend = std::min(svs[i].svEnd + halfSize, (int32_t) hdr[0]->target_len[refIndex]);
	    if ((_translocation(svs[i].svt)) || (svs[i].svt == 4)) {
	      rstart = svs[i].svStart;
	      rend = std::min(svs[i].svStart + halfSize, (int32_t) hdr[0]->target_len[refIndex]);
	    }
	    covbase = rangeSum(smallSV, (uint32_t) rstart, (uint32_t) rend);
	    covCount[file_c][svs[i].id].rightRC = covbase;
	  }
	}
      }
    }
    // Clean-up
    for(unsigned int file_c = 0; file_c < c.files.size(); ++file_c) {
      bam_hdr_destroy(hdr[file_c]);
      hts_idx_destroy(idx[file_c]);
      sam_close(samfile[file_c]);    
    }
  }

}

#endif
