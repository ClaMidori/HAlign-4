#pragma once
// HAlign-4 5D.4S: bounded-memory post-publication SP cost auditor.
// The score is a minimization cost, NOT biological homology/ancestry.
// match=0, mismatch=1, base-gap=2, gap-gap=0, linear gaps (not affine).
#include <array>
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ultralong::sp_quality {
namespace fs = std::filesystem;
struct Pair {
    std::size_t i=0,j=0;
    std::uint64_t both_bases=0, exact_bases=0, mismatches=0;
    std::uint64_t base_gap=0, both_gap=0, ambiguous_paired=0;
    std::uint64_t score=0;
    // HALIGN4_SP1_FMALIGN2_DUAL_PROFILE: legacy cost remains untouched.
    std::uint64_t fm_acgt_mismatches=0, fm_cost=0;
    std::uint64_t effective_columns() const {return both_bases+base_gap;}
};
struct Result {
    std::uint64_t columns=0, sum_score=0, effective_columns=0;
    std::uint64_t fm_sum=0;
    std::uint64_t paired=0, exact=0, mismatches=0, gaps=0, both_gap=0, ambiguous=0;
    std::vector<std::string> ids;
    std::vector<std::uint64_t> original_lengths;
    std::vector<Pair> pairs;
    double average()const {return static_cast<double>(sum_score)/pairs.size();}
    double normalized()const {return effective_columns ? static_cast<double>(sum_score)/effective_columns : 0.0;}
    // Reproduces FMAlign2 sp.py (master): mean over unordered pairs;
    // "scaled" divides by FULL MSA column count, not effective columns.
    double fm_average()const {return static_cast<double>(fm_sum)/pairs.size();}
    double fm_scaled()const {return fm_average()/columns;}
    // Paper text says /n; retained separately to disclose discrepancy.
    double fm_article_div_n()const {return static_cast<double>(fm_sum)/ids.size();}
};
inline void ensure_dna(char c) {
    if(c!='A'&&c!='C'&&c!='G'&&c!='T'&&c!='N'&&c!='-')
        throw std::runtime_error("SP: unexpected symbol in aligned row");
}
inline bool acgt(char c){return c=='A'||c=='C'||c=='G'||c=='T';}
inline Result score_raw_rows(const std::vector<fs::path>& rows,
                             const std::vector<std::string>& ids,
                             const std::vector<std::uint64_t>& original_lengths,
                             std::uint64_t expected_columns) {
    if(rows.size()<2||rows.size()>8||ids.size()!=rows.size()||
       original_lengths.size()!=rows.size()||expected_columns==0)
        throw std::invalid_argument("SP: invalid row count/shape");
    Result out;
    out.ids=ids;out.original_lengths=original_lengths;out.columns=expected_columns;
    for(const auto& row:rows)
        if(!fs::is_regular_file(row)||fs::file_size(row)!=expected_columns)
            throw std::runtime_error("SP: row missing or not rectangular");
    static constexpr std::size_t CHUNK=1<<16;
    std::array<char,CHUNK> aa{},bb{};
    for(std::size_t i=0;i<rows.size();++i){
        for(std::size_t j=i+1;j<rows.size();++j){
            std::ifstream a(rows[i],std::ios::binary),b(rows[j],std::ios::binary);
            if(!a||!b)throw std::runtime_error("SP: cannot open row spool");
            Pair p;p.i=i;p.j=j;
            std::uint64_t seen=0, consumed_i=0,consumed_j=0;
            while(seen<expected_columns){
                const auto want=static_cast<std::streamsize>(std::min<std::uint64_t>(CHUNK,expected_columns-seen));
                a.read(aa.data(),want);b.read(bb.data(),want);
                if(a.gcount()!=want||b.gcount()!=want)throw std::runtime_error("SP: short row read");
                for(std::streamsize k=0;k<want;++k){
                    const char x=aa[static_cast<std::size_t>(k)],y=bb[static_cast<std::size_t>(k)];
                    ensure_dna(x);ensure_dna(y);
                    consumed_i+=(x!='-');consumed_j+=(y!='-');
                    if(x=='-'&&y=='-')++p.both_gap;
                    else if(x=='-'||y=='-')++p.base_gap;
                    else {
                        ++p.both_bases;
                        if(!acgt(x)||!acgt(y))++p.ambiguous_paired;
                        if(x==y)++p.exact_bases;
                        else {
                            ++p.mismatches;
                            if(acgt(x)&&acgt(y))++p.fm_acgt_mismatches;
                        }
                    }
                }
                seen+=static_cast<std::uint64_t>(want);
            }
            if(a.bad()||b.bad()||consumed_i!=original_lengths[i]||consumed_j!=original_lengths[j])
                throw std::runtime_error("SP: original length / row content invariant violated");
            if(p.base_gap>std::numeric_limits<std::uint64_t>::max()/2 ||
               p.mismatches>std::numeric_limits<std::uint64_t>::max()-2*p.base_gap)
                throw std::overflow_error("SP: score overflow");
            p.score=p.mismatches+2*p.base_gap;
            // The FMAlign2 script counts ACGT mismatches=1; a non-gap
            // vs gap=2; gap-gap=2; N-N=2; N-ACGT=2.
            // These are the DEFAULT --match 0 --mismatch 1 --gap1 2 --gap2 2.
            if(p.base_gap>std::numeric_limits<std::uint64_t>::max()-p.both_gap ||
               p.base_gap+p.both_gap>std::numeric_limits<std::uint64_t>::max()-p.ambiguous_paired)
                throw std::overflow_error("FMAlign2 SP: category overflow");
            const auto fm_gap_group=p.base_gap+p.both_gap+p.ambiguous_paired;
            if(fm_gap_group>std::numeric_limits<std::uint64_t>::max()/2 ||
               p.fm_acgt_mismatches>std::numeric_limits<std::uint64_t>::max()-2*fm_gap_group)
                throw std::overflow_error("FMAlign2 SP: score overflow");
            p.fm_cost=p.fm_acgt_mismatches+2*fm_gap_group;
            if(out.fm_sum>std::numeric_limits<std::uint64_t>::max()-p.fm_cost)
                throw std::overflow_error("FMAlign2 SP: aggregate overflow");
            out.fm_sum+=p.fm_cost;
            if(out.sum_score>std::numeric_limits<std::uint64_t>::max()-p.score)
                throw std::overflow_error("SP: aggregate score overflow");
            out.sum_score+=p.score;
            out.effective_columns+=p.effective_columns();
            out.paired+=p.both_bases;out.exact+=p.exact_bases;
            out.mismatches+=p.mismatches;out.gaps+=p.base_gap;
            out.both_gap+=p.both_gap;out.ambiguous+=p.ambiguous_paired;
            out.pairs.push_back(p);
        }
    }
    return out;
}
inline std::string escaped(const std::string& s){
    std::ostringstream o;o<<'"';
    for(unsigned char c:s){
        if(c=='"'||c=='\\')o<<'\\'<<static_cast<char>(c);
        else if(c=='\n')o<<"\\n";
        else if(c=='\r')o<<"\\r";
        else if(c=='\t')o<<"\\t";
        else if(c<0x20){
            o<<"\\u00"<<"0123456789abcdef"[(c>>4)&15]<<"0123456789abcdef"[c&15];
        }else o<<static_cast<char>(c);
    }
    o<<'"';return o.str();
}
inline void write_json(const fs::path& destination,const Result& r){
    if(fs::exists(destination))throw std::runtime_error("SP report destination exists");
    std::ofstream f(destination,std::ios::out|std::ios::trunc);
    if(!f)throw std::runtime_error("cannot create SP report");
    f.imbue(std::locale::classic());f<<std::setprecision(15);
    f<<"{\n  \"schema\": \"halign4-sp-cost-v1\",\n"
      <<"  \"optimization\": \"MINIMIZE\",\n"
      <<"  \"scoring\": {\"exact\":0,\"mismatch\":1,\"base_gap\":2,\"gap_gap\":0,\"gap_model\":\"linear\"},\n"
      <<"  \"number_of_rows\": "<<r.ids.size()<<",\n"
      <<"  \"number_of_pairs\": "<<r.pairs.size()<<",\n"
      <<"  \"msa_columns\": "<<r.columns<<",\n"
      <<"  \"sp_sum\": "<<r.sum_score<<",\n"
      <<"  \"sp_avg\": "<<r.average()<<",\n"
      <<"  \"sp_fmalign2_sum\": "<<r.fm_sum<<",\n"
      <<"  \"sp_fmalign2_avg\": "<<r.fm_average()<<",\n"
      <<"  \"sp_fmalign2_scaled\": "<<r.fm_scaled()<<",\n"
      <<"  \"sp_fmalign2_article_div_n\": "<<r.fm_article_div_n()<<",\n"
      <<"  \"sp_fmalign2_profile\": {\"match\":0,\"mismatch\":1,\"gap1\":2,\"gap2\":2,\"normalizer\":\"unordered_pairs\",\"scale_divisor\":\"msa_columns\"},\n"
      <<"  \"sp_cost_per_effective_pair_column\": "<<r.normalized()<<",\n"
      <<"  \"paired_residue_pairs\": "<<r.paired<<",\n"
      <<"  \"exact_letter_pairs\": "<<r.exact<<",\n"
      <<"  \"mismatch_pairs\": "<<r.mismatches<<",\n"
      <<"  \"base_gap_pairs\": "<<r.gaps<<",\n"
      <<"  \"gap_gap_pairs_excluded_from_cost\": "<<r.both_gap<<",\n"
      <<"  \"ambiguous_paired_including_N\": "<<r.ambiguous<<",\n"
      <<"  \"effective_pair_columns\": "<<r.effective_columns<<",\n"
      <<"  \"pairwise\": [\n";
    for(std::size_t k=0;k<r.pairs.size();++k){
        const auto& p=r.pairs[k];
        const auto minlen=std::min(r.original_lengths[p.i],r.original_lengths[p.j]);
        f<<"    {\"row_a\": "<<escaped(r.ids[p.i])<<", \"row_b\": "<<escaped(r.ids[p.j])
         <<", \"sp_cost\": "<<p.score<<", \"sp_fmalign2_cost\": "<<p.fm_cost
         <<", \"aligned_residue_pairs\": "<<p.both_bases
         <<", \"exact_letter_pairs\": "<<p.exact_bases
         <<", \"mismatches\": "<<p.mismatches
         <<", \"base_gap\": "<<p.base_gap
         <<", \"gap_gap\": "<<p.both_gap
         <<", \"ambiguous_paired_including_N\": "<<p.ambiguous_paired
         <<", \"cost_per_effective_column\": "
         <<(p.effective_columns()?static_cast<double>(p.score)/p.effective_columns():0.0)
         <<", \"pair_coverage_of_shorter_read\": "
         <<(minlen?static_cast<double>(p.both_bases)/minlen:0.0)
         <<"}"<<(k+1<r.pairs.size()?",":"")<<"\n";
    }
    f<<"  ],\n  \"biological_homology_proven\": false\n}\n";
    f.flush();f.close();if(!f)throw std::runtime_error("SP report write failed");
}
} // namespace ultralong::sp_quality
