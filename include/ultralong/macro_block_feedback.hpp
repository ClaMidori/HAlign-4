#pragma once
// Stage 2: opt-in, contextual *local-block* recruitment. No cuts or MSA writes.
// Takes only PREVIOUSLY ACCEPTED block geometry, not candidate projections.
// A prediction must pass an independent sequence/uniqueness gate and native MSA.
#include "ultralong/virtual_macrocontexts.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string_view>
#include <vector>

namespace ultralong::macro_block_feedback {
using Pos=virtual_macrocontexts::Pos;
struct Prediction {
    Pos from=0,to=0;
    std::int64_t shift=0;
    std::size_t accepted_support=0;
};
struct Check {
    bool safe=false;
    std::size_t witnesses=0,matching=0,differing=0;
};

// Look only BACKWARD within the current virtual context, including accepted
// blocks of this SAME window. A view is a coordinate scope, NOT a trusted map.
// Two consecutive recent accepted blocks must imply exactly the same shift.
// Excludes indel spans, contradictory mappings, stale evidence, cursor overlap.
inline std::optional<Prediction> predict(
    const virtual_macrocontexts::Planner& planner,
    std::size_t pivot, std::size_t read,
    Pos ref_begin, Pos ref_end, Pos cursor, Pos query_bases,
    Pos max_local=12000) {
    const auto& views=planner.online_views();
    if(pivot>=views.size() || !read || ref_end<=ref_begin ||
       ref_end-ref_begin>max_local)return std::nullopt;
    const auto& v=views[pivot];
    if(ref_begin<v.ref_from || ref_end>v.ref_to ||
       v.first_window==0 || v.first_window>v.pivot_window ||
       v.pivot_window!=pivot+1)return std::nullopt;
    const auto& obs=planner.observations();
    std::vector<virtual_macrocontexts::LocalEvidence> recent;
    for(std::size_t wi=static_cast<std::size_t>(v.first_window-1);
        wi<=pivot;++wi){
        if(wi>=obs.size() || read>obs[wi].size())return std::nullopt;
        for(const auto& b:obs[wi][read-1]){
            if(b.ref_to>ref_begin || b.ref_from>=b.ref_to ||
               b.q_from>=b.q_to || b.ref_to-b.ref_from!=b.q_to-b.q_from)
                continue;
            // We need the LAST two recent accepted blocks, not every old block
            // (a true indel farther back should not poison local recruitment).
            recent.push_back(b);
            if(recent.size()>2)recent.erase(recent.begin());
        }
    }
    if(recent.size()!=2)return std::nullopt;
    const auto& a=recent[0];const auto& b=recent[1];
    if(a.ref_to>b.ref_from || a.q_to>b.q_from ||
       b.ref_to>ref_begin || ref_begin-b.ref_to>24000 ||
       b.ref_to-a.ref_from<3000)return std::nullopt;
    // Both blocks must have unambiguous, exact coordinate offsets.
    const auto da=static_cast<std::int64_t>(a.q_from)-static_cast<std::int64_t>(a.ref_from);
    const auto db=static_cast<std::int64_t>(b.q_from)-static_cast<std::int64_t>(b.ref_from);
    if(da!=db)return std::nullopt;
    if(ref_begin>static_cast<Pos>(std::numeric_limits<std::int64_t>::max()) ||
       ref_end>static_cast<Pos>(std::numeric_limits<std::int64_t>::max()))return std::nullopt;
    const auto q0=static_cast<std::int64_t>(ref_begin)+da;
    const auto q1=static_cast<std::int64_t>(ref_end)+da;
    if(q0<0 || q1<=q0 ||
       static_cast<std::uint64_t>(q0)<cursor ||
       static_cast<std::uint64_t>(q1)>query_bases)return std::nullopt;
    return Prediction{static_cast<Pos>(q0),static_cast<Pos>(q1),da,2};
}

// Match inside the real window sequences; local-window-wide uniqueness prevents
// blindly associating equal-looking repeat copies. Checks all ACGT and >=99.5%
// same-offset identity. No fixed 7-probe bottleneck: scans up to 256 positions.
// Slices stay <=100kb (the independent local planner's existing limit).
inline Check validate(std::string_view ref_window,
                      std::string_view query_window,
                      Pos local_ref_from, Pos local_ref_to,
                      Pos local_query_from,
                      Pos max_context=100000) {
    Check out;
    if(ref_window.size()>max_context || query_window.size()>max_context ||
       local_ref_to<=local_ref_from || local_ref_to>ref_window.size() ||
       local_query_from>query_window.size())return out;
    const std::size_t n=static_cast<std::size_t>(local_ref_to-local_ref_from);
    if(n<1024 || n>12000 || n>query_window.size()-local_query_from)return out;
    for(std::size_t j=0;j<n;++j){
        const char a=ref_window[local_ref_from+j],b=query_window[local_query_from+j];
        if((a!='A'&&a!='C'&&a!='G'&&a!='T') ||
           (b!='A'&&b!='C'&&b!='G'&&b!='T'))return out;
        if(a==b)++out.matching;else ++out.differing;
    }
    if(out.matching*1000<n*995)return out;
    constexpr std::size_t K=31;
    const std::size_t step=std::max<std::size_t>(31,(n+255)/256);
    std::uint8_t quarters=0;
    std::size_t first=n,last=0;
    for(std::size_t j=0;j+K<=n;j+=step){
        const std::string_view seed(ref_window.data()+local_ref_from+j,K);
        if(std::string_view(query_window.data()+local_query_from+j,K)!=seed)continue;
        const std::size_t rp=ref_window.find(seed),qp=query_window.find(seed);
        if(rp!=local_ref_from+j || qp!=local_query_from+j ||
           ref_window.find(seed,rp+1)!=std::string_view::npos ||
           query_window.find(seed,qp+1)!=std::string_view::npos)continue;
        ++out.witnesses;
        first=std::min(first,j);last=std::max(last,j);
        quarters|=static_cast<std::uint8_t>(1u<<std::min<std::size_t>(3,(4*j)/n));
    }
    const unsigned distinct=((quarters&1)!=0)+((quarters&2)!=0)+
        ((quarters&4)!=0)+((quarters&8)!=0);
    out.safe=out.witnesses>=3 && distinct>=2 && last-first>=n/2;
    return out;
}
}
