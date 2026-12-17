#pragma once
// HAlign-4 V36 RC0: oracle-blind, reference-anchored, five-step native rethread.
// Frozen port of experimental_scripts/halign4_v36_candidate_screen/candidate_screen.py
// and experimental_scripts/halign4_v36_multirepair_pilot/rethread.py.
// No external aligners, synthetic origins, F1 metrics, or oracle are accessed.
// This header is intentionally standalone for exact Python/native equivalence tests.

#include <algorithm>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace halign4_v36_rc0 {
using Rows = std::vector<std::string>;
using I64 = std::int64_t;

struct Options {
    int max_moves=5;
    int k=31;
    std::size_t target_span=4096;
    std::size_t max_span=8192;
};
struct Frontier { std::size_t x=0,y=0,oldcol=0,newcol=0; };
struct Interval { Frontier start,end; };
struct Features {
    I64 total_exact=0, total_mismatch=0;
    int positive_pairs=0, negative_pairs=0;
    std::vector<I64> exact_by_other;
};
struct Choice {
    std::size_t reference=0,move=0,span=0,lost_anchors=0;
    Interval interval;
    Features feat;
};
struct Step {
    int index=0;
    std::size_t reference=0,move=0,span=0,lost_anchors=0;
    I64 exact_gain=0,mismatch_delta=0;
    int positive_pairs=0,negative_pairs=0;
    std::size_t columns=0,scored_intervals=0;
};
struct Result {Rows rows;std::vector<Step> steps;};

inline void demand(bool cond,const char* why){if(!cond)throw std::runtime_error(why);}
inline void validate(const Rows& raw,const Rows& rows){
    demand(!rows.empty() && raw.size()==rows.size(),"V36_BAD_ROW_COUNT");
    const auto columns=rows.front().size();
    for(std::size_t i=0;i<rows.size();++i){
        demand(rows[i].size()==columns,"V36_NONRECTANGULAR");
        std::size_t j=0;
        for(char c:rows[i]){
            if(c=='-')continue;
            demand(j<raw[i].size() && c==raw[i][j],"V36_DNA_CHANGED");
            ++j;
        }
        demand(j==raw[i].size(),"V36_DNA_LENGTH_CHANGED");
    }
}
inline Rows ungapped(const Rows& rows){
    Rows raw(rows.size());
    for(std::size_t r=0;r<rows.size();++r){
        raw[r].reserve(rows[r].size());
        for(char c:rows[r])if(c!='-')raw[r].push_back(c);
    }
    return raw;
}
inline std::vector<I64> partners(const std::string& a,const std::string& b,
                                  std::size_t la,std::size_t lb){
    demand(a.size()==b.size(),"V36_PARTNER_NONRECTANGULAR");
    std::vector<I64> mate(la,-1);
    std::size_t i=0,j=0;
    for(std::size_t c=0;c<a.size();++c){
        if(a[c]!='-' && b[c]!='-'){
            demand(i<la && j<lb,"V36_PARTNER_COORDINATE");
            mate[i]=static_cast<I64>(j);
        }
        i+=(a[c]!='-');j+=(b[c]!='-');
    }
    demand(i==la && j==lb,"V36_PARTNER_LENGTH");
    return mate;
}
inline int base_code(char c){
    switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}
}
struct UniqueIndex {
    std::unordered_map<std::uint64_t,I64> positions;
    // Python dict preserves FIRST insertion order, including keys later made non-unique.
    std::vector<std::uint64_t> order;
};
inline UniqueIndex unique_kmers(const std::string& raw,int k){
    demand(k>=1 && k<=31,"V36_K_OUT_OF_RANGE");
    UniqueIndex result;
    const std::uint64_t mask=(std::uint64_t{1}<<(2*k))-1;
    std::uint64_t word=0;
    int valid=0;
    result.positions.reserve(raw.size()/4+1);
    result.order.reserve(raw.size()/4+1);
    for(std::size_t i=0;i<raw.size();++i){
        const int code=base_code(raw[i]);
        if(code<0){word=0;valid=0;continue;}
        word=((word<<2)|static_cast<unsigned>(code))&mask;
        ++valid;
        if(valid<k)continue;
        const auto pos=static_cast<I64>(i-static_cast<std::size_t>(k)+1);
        auto [it,inserted]=result.positions.emplace(word,pos);
        if(inserted)result.order.push_back(word);
        else it->second=-1;
    }
    return result;
}
inline std::vector<std::tuple<std::size_t,std::size_t,std::size_t>>
 pair_events(const std::string& a,const std::string& b){
    demand(a.size()==b.size(),"V36_EVENTS_NONRECTANGULAR");
    std::vector<std::tuple<std::size_t,std::size_t,std::size_t>> out;
    out.reserve(a.size()+1);
    out.emplace_back(0,0,0);
    std::size_t x=0,y=0;
    for(std::size_t c=0;c<a.size();++c){
        if(a[c]=='-' && b[c]=='-')continue;
        x+=(a[c]!='-');y+=(b[c]!='-');
        out.emplace_back(x,y,c+1);
    }
    out.back()=std::make_tuple(x,y,a.size());
    return out;
}
struct PairHash {
    std::size_t operator()(const std::pair<std::size_t,std::size_t>& v)const noexcept{
        std::size_t h=v.first;
        h ^= v.second + static_cast<std::size_t>(0x9e3779b97f4a7c15ULL)+(h<<6)+(h>>2);
        return h;
    }
};
inline std::vector<Frontier> pair_frontiers(const std::string& olda,const std::string& oldb,
                                           const std::string& newa,const std::string& newb){
    const auto o=pair_events(olda,oldb);
    const auto n=pair_events(newa,newb);
    std::unordered_map<std::pair<std::size_t,std::size_t>,std::size_t,PairHash> oldcol;
    oldcol.reserve(o.size()*2);
    for(auto [x,y,c]:o)oldcol[{x,y}]=c;
    std::vector<Frontier> shared;
    shared.reserve(std::min(o.size(),n.size()));
    for(auto [x,y,c]:n){
        const auto it=oldcol.find({x,y});
        if(it==oldcol.end())continue;
        Frontier f{x,y,it->second,c};
        if(shared.empty() || std::tie(f.x,f.y,f.oldcol,f.newcol)!=
                              std::tie(shared.back().x,shared.back().y,shared.back().oldcol,shared.back().newcol))
            shared.push_back(f);
    }
    demand(!shared.empty() && shared.front().x==0 && shared.front().y==0,
           "V36_MISSING_START_FRONTIER");
    demand(shared.back().x==std::get<0>(o.back()) &&
           shared.back().y==std::get<1>(o.back()) &&
           shared.back().oldcol==olda.size() && shared.back().newcol==newa.size(),
           "V36_MISSING_END_FRONTIER");
    for(std::size_t i=1;i<shared.size();++i){
        auto a=shared[i-1],b=shared[i];
        demand(a.x<=b.x && a.y<=b.y && a.oldcol<=b.oldcol && a.newcol<=b.newcol,
               "V36_UNSORTED_FRONTIERS");
    }
    return shared;
}
inline std::vector<Interval> macro_intervals(const std::vector<Frontier>& p,
                                              std::size_t target,std::size_t max_span){
    std::vector<Interval> result;
    std::size_t left=0;
    while(left+1<p.size()){
        const auto start=p[left];
        std::size_t right=left+1;
        while(right+1<p.size()){
            const auto f=p[right+1];
            const auto span=std::max(f.x-start.x,f.y-start.y);
            if(span>max_span || span>target)break;
            ++right;
        }
        const auto end=p[right];
        if(std::max(end.x-start.x,end.y-start.y)<=max_span &&
           end.x>start.x && end.y>start.y)
            result.push_back({start,end});
        left=right;
    }
    return result;
}
inline std::vector<std::size_t> lost_anchor_centers(
            const std::string& raw_a,const std::string& raw_b,
            const std::string& old_a,const std::string& old_b,
            const std::string& new_a,const std::string& new_b,
            const UniqueIndex& idxa,const UniqueIndex& idxb,int k){
    const auto op=partners(old_a,old_b,raw_a.size(),raw_b.size());
    const auto np=partners(new_a,new_b,raw_a.size(),raw_b.size());
    const auto offset=static_cast<std::size_t>(k/2);
    std::size_t next_allowed=0;
    std::vector<std::size_t> centers;
    for(const auto word:idxa.order){
        const auto ita=idxa.positions.find(word);
        if(ita==idxa.positions.end() || ita->second<0)continue;
        const auto i=static_cast<std::size_t>(ita->second);
        if(i<next_allowed)continue;
        const auto itb=idxb.positions.find(word);
        if(itb==idxb.positions.end() || itb->second<0)continue;
        const auto j=static_cast<std::size_t>(itb->second);
        if(i+static_cast<std::size_t>(k)>raw_a.size() ||
           j+static_cast<std::size_t>(k)>raw_b.size() || op[i]!=static_cast<I64>(j))continue;
        bool full=true;
        for(int t=1;t<k;++t){
            if(op[i+static_cast<std::size_t>(t)]!=static_cast<I64>(j+static_cast<std::size_t>(t))){
                full=false;break;
            }
        }
        if(!full)continue;
        next_allowed=i+static_cast<std::size_t>(k);
        if(np[i+offset]!=static_cast<I64>(j+offset))centers.push_back(i+offset);
    }
    return centers;
}

inline std::pair<std::size_t,std::size_t> exact_mismatch(const std::string& a,const std::string& b){
    demand(a.size()==b.size(),"V36_BAD_MATCH_WIDTH");
    std::size_t exact=0,mismatch=0;
    for(std::size_t i=0;i<a.size();++i){
        if(a[i]=='-' || b[i]=='-')continue;
        if(a[i]==b[i])++exact;
        else ++mismatch;
    }
    return {exact,mismatch};
}

// Merge ORIGINAL A-B pair projection with CURRENT full complement profile.
// `start`/`end` refer to column positions in the corresponding full MSAs.
inline Rows weave(const Rows& old,const Rows& current,
                 std::size_t a,std::size_t b,
                 std::size_t os,std::size_t oe,std::size_t ns,std::size_t ne){
    const auto n=old.size();
    demand(a!=b && old.size()==current.size() && oe>=os && ne>=ns,
           "V36_BAD_WEAVE_GEOMETRY");
    std::vector<std::size_t> oi,fi;
    oi.reserve(oe-os);fi.reserve(ne-ns);
    for(std::size_t c=os;c<oe;++c)
        if(old[a][c]!='-' || old[b][c]!='-')oi.push_back(c);
    for(std::size_t c=ns;c<ne;++c){
        bool informative=false;
        for(std::size_t r=0;r<n;++r)
            if(r!=b && current[r][c]!='-'){informative=true;break;}
        if(informative)fi.push_back(c);
    }
    Rows patch(n);
    for(auto& row:patch)row.reserve(std::max(oi.size(),fi.size())+128);
    std::string oldref,newref;
    for(auto c:oi)if(old[a][c]!='-')oldref.push_back(old[a][c]);
    for(auto c:fi)if(current[a][c]!='-')newref.push_back(current[a][c]);
    demand(oldref==newref,"V36_REFERENCE_BASES_DIFFER");
    auto append=[&](std::optional<std::size_t> fixed,char moving){
        bool informative=(moving!='-');
        for(std::size_t r=0;r<n;++r){
            if(r==b)continue;
            char ch=fixed.has_value() ? current[r][*fixed] : '-';
            patch[r].push_back(ch);
            informative |= ch!='-';
        }
        patch[b].push_back(moving);
        demand(informative,"V36_ALL_GAP_PATCH_COLUMN");
    };
    std::size_t i=0,j=0;
    while(true){
        const auto istart=i,jstart=j;
        while(i<oi.size() && old[a][oi[i]]=='-'){
            demand(old[b][oi[i]]!='-',"V36_OLD_GAP_EVENT_INVALID");
            ++i;
        }
        while(j<fi.size() && current[a][fi[j]]=='-')++j;
        const auto take=std::max(i-istart,j-jstart);
        for(std::size_t t=0;t<take;++t){
            const auto fixed=(jstart+t<j) ? std::optional<std::size_t>(fi[jstart+t]):std::nullopt;
            const char moving=(istart+t<i)?old[b][oi[istart+t]]:'-';
            append(fixed,moving);
        }
        if(i==oi.size() && j==fi.size())break;
        demand(i<oi.size() && j<fi.size(),"V36_REFERENCE_EVENT_COUNT_DIFFER");
        const char ca=old[a][oi[i]];
        demand(ca!='-' && current[a][fi[j]]==ca,"V36_REFERENCE_EVENT_MISMATCH");
        append(fi[j],old[b][oi[i]]);
        ++i;++j;
    }
    for(const auto& row:patch)demand(row.size()==patch[0].size(),"V36_BAD_PATCH_WIDTH");
    return patch;
}
inline Rows rethread_interval(const Rows& old,const Rows& current,const Choice& choice){
    const auto a=choice.reference,b=choice.move;
    const auto st=choice.interval.start,en=choice.interval.end;
    demand(st.x<en.x && st.y<en.y && en.oldcol<=old[0].size() &&
           en.newcol<=current[0].size(),"V36_INVALID_RETHREAD_SPAN");
    const auto patch=weave(old,current,a,b,st.oldcol,en.oldcol,st.newcol,en.newcol);
    Rows out(old.size());
    for(std::size_t r=0;r<current.size();++r){
        out[r].reserve(st.newcol+patch[r].size()+current[r].size()-en.newcol);
        out[r].append(current[r],0,st.newcol);
        out[r]+=patch[r];
        out[r].append(current[r],en.newcol,current[r].size()-en.newcol);
    }
    for(const auto& row:out)demand(row.size()==out.front().size(),"V36_BAD_HYBRID_WIDTH");
    const auto before=partners(old[a],old[b],
                 static_cast<std::size_t>(std::count_if(old[a].begin(),old[a].end(),[](char c){return c!='-';})),
                 static_cast<std::size_t>(std::count_if(old[b].begin(),old[b].end(),[](char c){return c!='-';})));
    const auto after=partners(out[a],out[b],before.size(),
                 static_cast<std::size_t>(std::count_if(old[b].begin(),old[b].end(),[](char c){return c!='-';})));
    for(std::size_t pos=st.x;pos<en.x;++pos)
        demand(before[pos]==after[pos],"V36_PAIR_PROJECTION_NOT_RESTORED");
    return out;
}
inline void verify_moved(const Rows& raw,const Rows& before,const Rows& after,std::size_t moved){
    validate(raw,after);
    for(std::size_t a=0;a<before.size();++a){
        for(std::size_t b=a+1;b<before.size();++b){
            if(raw[a]==raw[b])demand(after[a]==after[b],"V36_EXACT_DUPLICATE_BROKEN");
            if(a==moved || b==moved)continue;
            demand(partners(before[a],before[b],raw[a].size(),raw[b].size())==
                   partners(after[a],after[b],raw[a].size(),raw[b].size()),
                   "V36_COMPLEMENT_PAIR_CHANGED");
        }
    }
}
inline Features score_candidate(const Rows& current,const Rows& old,
                                std::size_t a,std::size_t b,const Interval& interval){
    const auto os=interval.start.oldcol,oe=interval.end.oldcol;
    const auto ns=interval.start.newcol,ne=interval.end.newcol;
    const auto patch=weave(old,current,a,b,os,oe,ns,ne);
    Features f;
    f.exact_by_other.reserve(old.size()-1);
    for(std::size_t other=0;other<old.size();++other){
        if(other==b)continue;
        std::size_t before_exact=0,before_mis=0;
        for(std::size_t c=ns;c<ne;++c){
            auto ca=current[b][c],cb=current[other][c];
            if(ca=='-' || cb=='-')continue;
            if(ca==cb)++before_exact;else ++before_mis;
        }
        auto [after_exact,after_mis]=exact_mismatch(patch[b],patch[other]);
        const auto delta=static_cast<I64>(after_exact)-static_cast<I64>(before_exact);
        f.exact_by_other.push_back(delta);
        f.total_exact+=delta;
        f.total_mismatch+=static_cast<I64>(after_mis)-static_cast<I64>(before_mis);
        f.positive_pairs+=(delta>0);
        f.negative_pairs+=(delta<0);
    }
    return f;
}
inline std::optional<Choice> choose_one(const Rows& raw,const Rows& old,
                                        const Rows& current,
                                        const std::vector<UniqueIndex>& indexes,
                                        const Options& opts,std::size_t& scored){
    std::optional<Choice> best;
    for(std::size_t a=0;a<raw.size();++a){
        for(std::size_t b=0;b<raw.size();++b){
            if(a==b)continue;
            bool duplicate=false;
            for(std::size_t other=0;other<raw.size();++other)
                if(other!=b && raw[b]==raw[other]){duplicate=true;break;}
            if(duplicate)continue;
            const auto frontiers=pair_frontiers(old[a],old[b],current[a],current[b]);
            if(frontiers.size()<3)continue;
            const auto centers=lost_anchor_centers(raw[a],raw[b],old[a],old[b],
                                        current[a],current[b],indexes[a],indexes[b],opts.k);
            if(centers.empty())continue;
            for(const auto& interval:macro_intervals(frontiers,opts.target_span,opts.max_span)){
                const auto left=std::lower_bound(centers.begin(),centers.end(),interval.start.x);
                const auto right=std::lower_bound(centers.begin(),centers.end(),interval.end.x);
                const auto lost=static_cast<std::size_t>(right-left);
                if(lost==0)continue;
                ++scored;
                const auto span=std::max(interval.end.x-interval.start.x,
                                         interval.end.y-interval.start.y);
                const auto feat=score_candidate(current,old,a,b,interval);
                if(feat.total_exact<=0)continue;
                Choice c{a,b,span,lost,interval,feat};
                const auto rank=[](const Choice& z){
                    return std::tuple<I64,int,int,std::size_t,I64>(
                        z.feat.total_exact,z.feat.positive_pairs,-z.feat.negative_pairs,
                        z.lost_anchors,-static_cast<I64>(z.span));
                };
                // Python uses strictly greater comparison; ties keep the first hit.
                if(!best || rank(c)>rank(*best))best=std::move(c);
            }
        }
    }
    return best;
}
inline Result repair(const Rows& raw,const Rows& old,Rows current,Options opts={},
                     const std::function<void(const Step&,const Rows&)>& onstep={}){
    demand(opts.max_moves>=1 && opts.max_moves<=5 && opts.k>=1 && opts.k<=31 &&
           opts.target_span>0 && opts.max_span>=opts.target_span,"V36_BAD_OPTIONS");
    validate(raw,old);validate(raw,current);
    demand(raw.size()>=2 && raw.size()<=8,"V36_UNSUPPORTED_ROW_COUNT");
    std::vector<UniqueIndex> indexes;
    indexes.reserve(raw.size());
    for(const auto& row:raw)indexes.push_back(unique_kmers(row,opts.k));
    Result result;
    for(int step=1;step<=opts.max_moves;++step){
        std::size_t scored=0;
        auto choice=choose_one(raw,old,current,indexes,opts,scored);
        if(!choice)break;
        Rows next=rethread_interval(old,current,*choice);
        verify_moved(raw,current,next,choice->move);
        I64 exact_delta=0;
        for(std::size_t other=0;other<raw.size();++other){
            if(other==choice->move)continue;
            auto first=exact_mismatch(current[choice->move],current[other]).first;
            auto second=exact_mismatch(next[choice->move],next[other]).first;
            exact_delta+=static_cast<I64>(second)-static_cast<I64>(first);
        }
        demand(exact_delta==choice->feat.total_exact && exact_delta>0,
               "V36_LOCAL_SCORE_GLOBAL_MISMATCH");
        result.steps.push_back({step,choice->reference,choice->move,choice->span,
                         choice->lost_anchors,exact_delta,choice->feat.total_mismatch,
                         choice->feat.positive_pairs,choice->feat.negative_pairs,
                         next.front().size(),scored});
        if(onstep)onstep(result.steps.back(),next);
        current=std::move(next);
    }
    result.rows=std::move(current);
    return result;
}
} // namespace halign4_v36_rc0
