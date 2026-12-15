#pragma once
// Stage 10 experimental, OPT-IN only. No comparator/oracle is consulted.
// Anchored, reference-star progressive MSA candidate, with bounded affine DP
// between globally unique exact seeds. Larger unsupported intervals remain
// unaligned rather than inventing pairwise homology. Global optimum NOT claimed.
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ultralong::quality_global {
struct Params {
    std::size_t seed_length=31, query_stride=16, anchor_spacing=2048;
    std::size_t max_gap=12000, max_band=1024;
    std::size_t max_bases=64000000, max_rows=8, min_seeds=12;
    double min_pair_identity=0.78, min_pair_coverage=0.35;
};
struct Stats {
    std::size_t seed_hits=0, chains=0, anchors=0, aligned_bases=0;
    std::size_t unaligned_ref_bases=0, unaligned_query_bases=0;
};
struct Result {
    bool valid=false;
    std::string reason;
    std::vector<std::string> rows;
    std::vector<Stats> per_read;
    std::size_t columns=0;
};
inline int digit(char c){
    switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}
}
inline void check_dna(const std::string& s){
    for(char c:s)if(digit(c)<0 && c!='N')throw std::invalid_argument("stage10 requires uppercase A/C/G/T/N");
}
struct Seed {std::uint32_t a=0,b=0;};
class ReferenceIndex {
public:
    ReferenceIndex(const std::string& ref, std::size_t k): k_(k){
        if(k_<12 || k_>31)throw std::invalid_argument("stage10 k must be 12..31");
        if(ref.size()>std::numeric_limits<std::uint32_t>::max())
            throw std::invalid_argument("stage10 reference exceeds 32-bit index cap");
        auto mask=(std::uint64_t(1)<<(2*k_))-1;
        index_.reserve(ref.size()/2+1);
        std::uint64_t key=0;
        std::size_t valid=0;
        for(std::size_t i=0;i<ref.size();++i){
            int d=digit(ref[i]);
            if(d<0){key=0;valid=0;continue;}
            key=((key<<2)|static_cast<unsigned>(d))&mask;
            if(++valid<k_)continue;
            const auto p=static_cast<std::uint32_t>(i+1-k_);
            const auto [it,inserted]=index_.emplace(key,p);
            if(!inserted)it->second=invalid;
        }
    }
    std::vector<Seed> matches(const std::string& q,std::size_t stride)const{
        if(stride==0)throw std::invalid_argument("stage10 stride cannot be 0");
        auto mask=(std::uint64_t(1)<<(2*k_))-1;
        std::uint64_t key=0;
        std::size_t valid=0;
        std::vector<Seed> seeds;
        seeds.reserve(q.size()/stride+1);
        for(std::size_t i=0;i<q.size();++i){
            int d=digit(q[i]);
            if(d<0){key=0;valid=0;continue;}
            key=((key<<2)|static_cast<unsigned>(d))&mask;
            if(++valid<k_)continue;
            auto pos=i+1-k_;
            if(pos%stride)continue;
            auto it=index_.find(key);
            if(it!=index_.end() && it->second!=invalid)
                seeds.push_back({it->second,static_cast<std::uint32_t>(pos)});
        }
        std::sort(seeds.begin(),seeds.end(),[](const Seed& x,const Seed& y){
            return x.a!=y.a?x.a<y.a:x.b<y.b;
        });
        return seeds;
    }
private:
    static constexpr std::uint32_t invalid=std::numeric_limits<std::uint32_t>::max();
    std::size_t k_;
    std::unordered_map<std::uint64_t,std::uint32_t> index_;
};
inline std::vector<Seed> collinear_chain(const std::vector<Seed>& seeds,std::size_t k,std::size_t spacing){
    if(seeds.empty())return {};
    // Strict LIS on query positions; the input is reference-sorted.
    std::vector<std::size_t> tails,prev(seeds.size(),seeds.size());
    for(std::size_t i=0;i<seeds.size();++i){
        const auto it=std::lower_bound(tails.begin(),tails.end(),seeds[i].b,
            [&](std::size_t p,std::uint32_t v){return seeds[p].b<v;});
        auto depth=static_cast<std::size_t>(it-tails.begin());
        if(depth)prev[i]=tails[depth-1];
        if(it==tails.end())tails.push_back(i);else *it=i;
    }
    std::vector<Seed> seq;
    for(std::size_t i=tails.back();i!=seeds.size();i=prev[i])seq.push_back(seeds[i]);
    std::reverse(seq.begin(),seq.end());
    std::vector<Seed> out;
    for(const auto& x:seq){
        if(out.empty() || (x.a>=out.back().a+std::max(k,spacing) &&
                           x.b>=out.back().b+std::max(k,spacing)))out.push_back(x);
    }
    return out;
}
struct Triple {
    int m=1000000000,i=1000000000,d=1000000000;
    int get(int x)const{return x==0?m:x==1?i:d;}
};
struct Trace {std::uint8_t m=3,i=3,d=3; int get(int x)const{return x==0?m:x==1?i:d;}};
inline int argmin(const Triple& t){return t.m<=t.i && t.m<=t.d?0:(t.i<=t.d?1:2);}
inline int safeadd(int x,int cost){return x>=100000000?1000000000:x+cost;}
inline bool affine_segment(const std::string& a,std::size_t a0,std::size_t na,
                           const std::string& b,std::size_t b0,std::size_t nb,
                           const Params& cfg,std::string& ao,std::string& bo){
    if(!na && !nb)return true;
    if(std::max(na,nb)>cfg.max_gap ||
       (std::max(na,nb)-std::min(na,nb))>cfg.max_band/2)return false;
    const std::size_t band=std::min(cfg.max_band,
        std::max<std::size_t>(64,(std::max(na,nb)-std::min(na,nb))+96));
    struct Row {std::size_t lo=0; std::vector<Trace> trace;};
    std::vector<Row> rows(na+1);
    std::vector<Triple> previous,current;
    std::size_t prevlo=0;
    for(std::size_t i=0;i<=na;++i){
        auto lo=i>band?i-band:0;
        auto hi=std::min(nb,i+band);
        if(lo>hi)return false;
        current.assign(hi-lo+1,Triple{});
        rows[i].lo=lo;
        rows[i].trace.assign(hi-lo+1,Trace{});
        auto fromprev=[&](std::size_t j)->Triple{
            return j>=prevlo && j-prevlo<previous.size()?previous[j-prevlo]:Triple{};
        };
        for(std::size_t j=lo;j<=hi;++j){
            auto& val=current[j-lo];
            auto& tr=rows[i].trace[j-lo];
            if(!i && !j){val.m=0;continue;}
            if(i && j){
                auto p=fromprev(j-1);int choice=argmin(p);
                const auto ca=a[a0+i-1],cb=b[b0+j-1];
                val.m=safeadd(p.get(choice),ca==cb?0:(ca=='N'||cb=='N'?2:3));
                tr.m=static_cast<std::uint8_t>(choice);
            }
            if(j>lo){
                auto p=current[j-lo-1];
                Triple c{safeadd(p.m,6),safeadd(p.i,1),safeadd(p.d,6)};
                auto choice=argmin(c);val.i=c.get(choice);tr.i=static_cast<std::uint8_t>(choice);
            }
            if(i){
                auto p=fromprev(j);
                Triple c{safeadd(p.m,6),safeadd(p.i,6),safeadd(p.d,1)};
                auto choice=argmin(c);val.d=c.get(choice);tr.d=static_cast<std::uint8_t>(choice);
            }
        }
        previous.swap(current);
        prevlo=lo;
    }
    if(nb<prevlo || nb-prevlo>=previous.size())return false;
    int state=argmin(previous[nb-prevlo]);
    if(previous[nb-prevlo].get(state)>=100000000)return false;
    std::string left,right;
    left.reserve(na+nb);right.reserve(na+nb);
    std::size_t i=na,j=nb;
    while(i || j){
        const auto& row=rows[i];
        if(j<row.lo || j-row.lo>=row.trace.size())return false;
        int predecessor=row.trace[j-row.lo].get(state);
        if(predecessor==3)return false;
        if(state==0){
            if(!i || !j)return false;
            left.push_back(a[a0+i-1]);right.push_back(b[b0+j-1]);--i;--j;
        }else if(state==1){
            if(!j)return false;
            left.push_back('-');right.push_back(b[b0+j-1]);--j;
        }else{
            if(!i)return false;
            left.push_back(a[a0+i-1]);right.push_back('-');--i;
        }
        state=predecessor;
    }
    std::reverse(left.begin(),left.end());std::reverse(right.begin(),right.end());
    ao+=left;bo+=right;
    return true;
}
inline void append_private(const std::string& a,std::size_t a0,std::size_t na,
                           const std::string& b,std::size_t b0,std::size_t nb,
                           std::string& ar,std::string& br){
    // Never infer homology where no bounded, anchored alignment exists.
    ar.append(a,a0,na);ar.append(nb,'-');
    br.append(na,'-');br.append(b,b0,nb);
}
struct Projection {
    std::vector<char> bases;
    std::vector<std::string> insertions;
    Stats stats;
};
inline bool build_projection(const std::string& ref,const std::string& query,
                             const ReferenceIndex& index,const Params& cfg,
                             Projection& out,std::string& reason){
    const auto seeds=index.matches(query,cfg.query_stride);
    auto chain=collinear_chain(seeds,cfg.seed_length,cfg.anchor_spacing);
    out.stats.seed_hits=seeds.size();out.stats.chains=chain.size();out.stats.anchors=chain.size();
    if(chain.size()<cfg.min_seeds){reason="INSUFFICIENT_UNIQUE_COLLINEAR_SEEDS";return false;}
    std::string ra,qa;
    ra.reserve(ref.size()+query.size()/16);qa.reserve(ra.capacity());
    std::size_t pa=0,pb=0;
    for(const auto& anchor:chain){
        if(anchor.a<pa || anchor.b<pb)continue;
        const auto na=static_cast<std::size_t>(anchor.a)-pa;
        const auto nb=static_cast<std::size_t>(anchor.b)-pb;
        if(!affine_segment(ref,pa,na,query,pb,nb,cfg,ra,qa)){
            append_private(ref,pa,na,query,pb,nb,ra,qa);
            out.stats.unaligned_ref_bases+=na;out.stats.unaligned_query_bases+=nb;
        }
        ra.append(ref,anchor.a,cfg.seed_length);
        qa.append(query,anchor.b,cfg.seed_length);
        pa=static_cast<std::size_t>(anchor.a)+cfg.seed_length;
        pb=static_cast<std::size_t>(anchor.b)+cfg.seed_length;
    }
    const auto na=ref.size()-pa,nb=query.size()-pb;
    if(!affine_segment(ref,pa,na,query,pb,nb,cfg,ra,qa)){
        append_private(ref,pa,na,query,pb,nb,ra,qa);
        out.stats.unaligned_ref_bases+=na;out.stats.unaligned_query_bases+=nb;
    }
    if(ra.size()!=qa.size()){reason="PAIRWISE_SHAPE";return false;}
    out.bases.assign(ref.size(),'-');
    out.insertions.resize(ref.size()+1);
    std::size_t refpos=0,querypos=0,paired=0,match=0;
    for(std::size_t i=0;i<ra.size();++i){
        const auto x=ra[i],y=qa[i];
        if(x!='-'){
            if(refpos>=ref.size()||ref[refpos]!=x){reason="REFERENCE_DNA_CHANGED";return false;}
            out.bases[refpos++]=y;
        }else if(y!='-'){
            out.insertions[refpos].push_back(y);
        }else{reason="DOUBLE_GAP_IN_PROJECTION";return false;}
        if(y!='-'){
            if(querypos>=query.size()||query[querypos]!=y){reason="QUERY_DNA_CHANGED";return false;}
            ++querypos;
        }
        if(x!='-' && y!='-'){
            ++paired;
            if(x==y && x!='N')++match;
        }
    }
    if(refpos!=ref.size()||querypos!=query.size()){reason="INCOMPLETE_SEQUENCE";return false;}
    out.stats.aligned_bases=paired;
    const auto denom=std::min(ref.size(),query.size());
    if(!paired || double(paired)/denom<cfg.min_pair_coverage ||
       double(match)/paired<cfg.min_pair_identity){
        reason="PAIRWISE_EVIDENCE_BELOW_GATE";return false;
    }
    return true;
}
inline Result reconstruct(const std::vector<std::string>& dna,const Params& cfg={}){
    Result out;
    if(dna.size()<2 || dna.size()>cfg.max_rows){out.reason="READ_COUNT_OUTSIDE_CAP";return out;}
    std::size_t total=0;
    for(const auto& seq:dna){
        check_dna(seq);
        if(seq.empty() || seq.size()>cfg.max_bases ||
           total>cfg.max_bases-seq.size()){
            out.reason="INPUT_OUTSIDE_CAP";return out;
        }
        total+=seq.size();
    }
    const auto& ref=dna.front();
    ReferenceIndex index(ref,cfg.seed_length);
    std::vector<Projection> projections(dna.size());
    out.per_read.resize(dna.size());
    for(std::size_t i=1;i<dna.size();++i){
        bool dup=false;
        for(std::size_t earlier=1;earlier<i;++earlier){
            if(dna[i]==dna[earlier]){
                projections[i]=projections[earlier];out.per_read[i]=out.per_read[earlier];dup=true;break;
            }
        }
        if(dup)continue;
        if(dna[i]==ref){
            projections[i].bases.assign(ref.begin(),ref.end());
            projections[i].insertions.resize(ref.size()+1);
            projections[i].stats.aligned_bases=ref.size();
        }else{
            std::string reason;
            if(!build_projection(ref,dna[i],index,cfg,projections[i],reason)){
                out.reason="READ_"+std::to_string(i)+":"+reason;return out;
            }
        }
        out.per_read[i]=projections[i].stats;
    }
    // For insertions at the same reference boundary, only identical inserted
    // strings are co-columned. Distinct insertions remain separate: left
    // padding would otherwise invent homology without supporting anchors.
    std::size_t columns=ref.size();
    for(std::size_t p=0;p<=ref.size();++p){
        for(std::size_t r=1;r<dna.size();++r){
            const auto& ins=projections[r].insertions[p];
            if(ins.empty())continue;
            bool seen=false;
            for(std::size_t earlier=1;earlier<r;++earlier)
                if(projections[earlier].insertions[p]==ins){seen=true;break;}
            if(seen)continue;
            if(ins.size()>cfg.max_bases || columns>cfg.max_bases-ins.size()){
                out.reason="OUTPUT_WIDTH_OUTSIDE_CAP";return out;
            }
            columns+=ins.size();
        }
    }
    out.rows.assign(dna.size(),std::string());
    for(auto& row:out.rows)row.reserve(columns);
    for(std::size_t p=0;p<=ref.size();++p){
        for(std::size_t r=1;r<dna.size();++r){
            const auto& ins=projections[r].insertions[p];
            if(ins.empty())continue;
            bool seen=false;
            for(std::size_t earlier=1;earlier<r;++earlier)
                if(projections[earlier].insertions[p]==ins){seen=true;break;}
            if(seen)continue;
            out.rows[0].append(ins.size(),'-');
            for(std::size_t q=1;q<dna.size();++q){
                if(projections[q].insertions[p]==ins)out.rows[q]+=ins;
                else out.rows[q].append(ins.size(),'-');
            }
        }
        if(p<ref.size()){
            out.rows[0].push_back(ref[p]);
            for(std::size_t r=1;r<dna.size();++r)
                out.rows[r].push_back(projections[r].bases[p]);
        }
    }
    for(std::size_t r=0;r<dna.size();++r){
        if(out.rows[r].size()!=columns){out.reason="BAD_WIDTH";out.rows.clear();return out;}
        std::string observed;observed.reserve(dna[r].size());
        for(char c:out.rows[r])if(c!='-')observed.push_back(c);
        if(observed!=dna[r]){out.reason="BAD_DNA";out.rows.clear();return out;}
    }
    out.valid=true;out.reason="VALID_ANCHOR_STAR_CANDIDATE";out.columns=columns;
    return out;
}
} // namespace ultralong::quality_global
