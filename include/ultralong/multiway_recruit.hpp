#pragma once
// HAlign-4 Stage4B: oracle-free, opt-in multi-read local candidate proposals.
// Virtual coordinates only. Never changes DNA, abPOA, Stage, divergence rescue,
// or native SP calculation. Not an assertion of ancestral homology.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string_view>
#include <vector>
#include <limits>

namespace ultralong::multiway_recruit {
using Pos=std::uint64_t;
struct Proposal {
    Pos from=0,to=0; // local query-window coordinates
    std::size_t unique_seeds=0;
    std::uint64_t span=0;
    std::int64_t left_shift=0,right_shift=0;
};
struct Anchor { std::size_t ref=0,query=0; };
inline bool is_dna(std::string_view x){
    for(char c:x)if(c!='A'&&c!='C'&&c!='G'&&c!='T')return false;
    return true;
}
inline std::optional<Proposal> propose(std::string_view ref_window,
                                      std::string_view query_window,
                                      Pos ref_from,Pos ref_to,
                                      Pos min_query_cursor,
                                      Pos max_local=12000){
    constexpr std::size_t K=31;
    if(ref_window.size()>100000 || query_window.size()>100000 ||
       ref_to<=ref_from || ref_to>ref_window.size() ||
       ref_to-ref_from>max_local || ref_to-ref_from<1024 ||
       min_query_cursor>query_window.size())return std::nullopt;
    const auto n=static_cast<std::size_t>(ref_to-ref_from);
    const auto step=std::max<std::size_t>(37,(n+95)/96);
    std::vector<Anchor> anchors;
    anchors.reserve(100);
    for(std::size_t j=0;j+K<=n;j+=step){
        const std::size_t ri=static_cast<std::size_t>(ref_from)+j;
        const auto seed=ref_window.substr(ri,K);
        if(!is_dna(seed) || ref_window.find(seed)!=ri ||
           ref_window.find(seed,ri+1)!=std::string_view::npos)continue;
        const auto qi=query_window.find(seed);
        if(qi==std::string_view::npos || qi<min_query_cursor ||
           query_window.find(seed,qi+1)!=std::string_view::npos)continue;
        anchors.push_back({ri,qi});
    }
    if(anchors.size()<5)return std::nullopt;
    std::uint8_t quarters=0;
    const std::size_t first=anchors.front().ref-static_cast<std::size_t>(ref_from);
    const std::size_t last=anchors.back().ref-static_cast<std::size_t>(ref_from);
    if(last-first<n*3/5)return std::nullopt;
    for(std::size_t k=0;k<anchors.size();++k){
        const auto& a=anchors[k];
        const auto fraction=(a.ref-static_cast<std::size_t>(ref_from))*4/n;
        quarters|=static_cast<std::uint8_t>(1u<<std::min<std::size_t>(3,fraction));
        if(k){
            const auto& b=anchors[k-1];
            if(a.ref<=b.ref || a.query<=b.query)return std::nullopt;
            const auto rdist=a.ref-b.ref, qdist=a.query-b.query;
            if(rdist>qdist+600 || qdist>rdist+600)return std::nullopt;
        }
    }
    const auto distinct=((quarters&1u)!=0)+((quarters&2u)!=0)+
                        ((quarters&4u)!=0)+((quarters&8u)!=0);
    if(distinct<3)return std::nullopt;
    const auto left=static_cast<std::int64_t>(anchors.front().query)-
                    static_cast<std::int64_t>(anchors.front().ref);
    const auto right=static_cast<std::int64_t>(anchors.back().query)-
                     static_cast<std::int64_t>(anchors.back().ref);
    if(right-left>600 || left-right>600 ||
       ref_from>static_cast<Pos>(std::numeric_limits<std::int64_t>::max()) ||
       ref_to>static_cast<Pos>(std::numeric_limits<std::int64_t>::max()))
        return std::nullopt;
    const auto q0=static_cast<std::int64_t>(ref_from)+left;
    const auto q1=static_cast<std::int64_t>(ref_to)+right;
    if(q0<0 || q1<=q0 ||
       static_cast<Pos>(q0)<min_query_cursor ||
       static_cast<Pos>(q1)>query_window.size() ||
       static_cast<Pos>(q1-q0)>max_local)return std::nullopt;
    // Every unique anchor used as evidence must lie inside the proposed span.
    for(const auto& a:anchors)
        if(a.query<static_cast<std::size_t>(q0) ||
           a.query+K>static_cast<std::size_t>(q1))return std::nullopt;
    return Proposal{static_cast<Pos>(q0),static_cast<Pos>(q1),
                    anchors.size(),static_cast<Pos>(last-first+K),left,right};
}
} // namespace ultralong::multiway_recruit
