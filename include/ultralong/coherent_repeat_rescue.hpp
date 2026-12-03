#pragma once
// 5D.4P: conservative fallback for near-identical repetitive windows.
// Only called after the 5D.4E opt-in rescue fails, never on the default path.
// Truth-free: does not inspect ancestral annotations or benchmark-specific strings.
#include "ultralong/divergence_rescue.hpp"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <optional>
#include <string_view>
#include <vector>

namespace ultralong::coherent_repeat_rescue {
using ultralong::divergence_rescue::Interval;
using ultralong::divergence_rescue::Settings;
using ultralong::divergence_rescue::Witness;
namespace d4e = ultralong::divergence_rescue;

// This fallback is deliberately HIGH-IDENTITY only. It must not weaken the
// original 5D.4E evidence gate for highly divergent or unrelated reads.
inline std::optional<Interval> seek(std::string_view ref_window,
                                   std::string_view query_chunk,
                                   std::uint64_t query_chunk_from,
                                   std::uint64_t ref_from,
                                   std::uint64_t reference_total,
                                   std::uint64_t query_total,
                                   std::uint64_t query_cursor,
                                   Settings cfg={}) {
    if(!reference_total || !query_total || !cfg.probe_bases ||
       cfg.probes<5 || cfg.min_witnesses<5 || cfg.min_witnesses>cfg.probes ||
       cfg.probe_bases>ref_window.size()/2 ||
       cfg.probe_bases>query_chunk.size() || query_chunk.size()>100000 ||
       ref_from>reference_total || ref_window.size()>reference_total-ref_from ||
       query_chunk_from>query_total || query_chunk.size()>query_total-query_chunk_from)
        return std::nullopt;
    // 160/192 ~83%: limited to strong collinear evidence. The fallback is
    // not a substitute for the broader, existing divergent-rescue algorithm.
    const unsigned high_score=std::max<unsigned>(cfg.min_matches,
                              (unsigned)((5*cfg.probe_bases+5)/6));
    const auto max_probe=ref_window.size()-cfg.probe_bases;
    struct Probe { std::uint64_t ref, best_query; unsigned best; bool ambiguous; };
    std::vector<Witness> unique;
    std::vector<Probe> ambiguous;
    for(unsigned i=0;i<cfg.probes;++i){
        const std::uint64_t rp=ref_from+(max_probe*i)/(cfg.probes-1);
        const auto probe=ref_window.substr(static_cast<std::size_t>(rp-ref_from),cfg.probe_bases);
        if(!d4e::informative(probe)) continue;
        const auto predicted=d4e::expected(rp,reference_total,query_total);
        const auto first=predicted>cfg.search_radius?predicted-cfg.search_radius:0;
        const auto last=std::min<std::uint64_t>(query_total-cfg.probe_bases,
            predicted>std::numeric_limits<std::uint64_t>::max()-cfg.search_radius?
            query_total:predicted+cfg.search_radius);
        if(last<first)continue;
        int best=-1;
        std::uint64_t bp=0;
        for(std::uint64_t q=first;q<=last;++q){
            if(q<query_chunk_from || q-query_chunk_from>query_chunk.size()-cfg.probe_bases)continue;
            const int sc=d4e::score(probe,query_chunk.substr(
                        static_cast<std::size_t>(q-query_chunk_from),cfg.probe_bases));
            if(sc>best){best=sc;bp=q;}
        }
        if(best<static_cast<int>(high_score))continue;
        int second=-1;
        for(std::uint64_t q=first;q<=last;++q){
            if(q<query_chunk_from || q-query_chunk_from>query_chunk.size()-cfg.probe_bases)continue;
            const auto dist=q>bp?q-bp:bp-q;
            if(dist<cfg.probe_bases)continue;
            const int sc=d4e::score(probe,query_chunk.substr(
                        static_cast<std::size_t>(q-query_chunk_from),cfg.probe_bases));
            second=std::max(second,sc);
        }
        if(second>=best-static_cast<int>(cfg.ambiguity_margin))
            ambiguous.push_back({rp,bp,static_cast<unsigned>(best),true});
        else
            unique.push_back({rp,bp,static_cast<unsigned>(best)});
    }
    // Four non-ambiguous, high-scoring and spatially distributed anchors must
    // already establish a near-exact trajectory. No blind four-witness pass.
    if(unique.size()<4 || ambiguous.empty())return std::nullopt;
    std::vector<Witness> strong;
    for(const auto& pivot:unique){
        const auto pivot_delta=static_cast<std::int64_t>(pivot.query)-
            static_cast<std::int64_t>(d4e::expected(pivot.ref,reference_total,query_total));
        std::vector<Witness> chain;
        for(const auto& w:unique){
            const auto delta=static_cast<std::int64_t>(w.query)-
                static_cast<std::int64_t>(d4e::expected(w.ref,reference_total,query_total));
            if(delta-pivot_delta>32 || pivot_delta-delta>32)continue;
            if(!chain.empty() && w.query<=chain.back().query)continue;
            chain.push_back(w);
        }
        if(chain.size()>strong.size())strong=std::move(chain);
    }
    if(strong.size()<4 || strong.size()!=unique.size() ||
       strong.back().ref-strong.front().ref<ref_window.size()/2)return std::nullopt;
    std::vector<std::int64_t> offsets;
    for(const auto& w:strong)
        offsets.push_back(static_cast<std::int64_t>(w.query)-
                         static_cast<std::int64_t>(d4e::expected(w.ref,reference_total,query_total)));
    std::sort(offsets.begin(),offsets.end());
    const auto median=offsets[offsets.size()/2];
    if(offsets.back()-offsets.front()>32)return std::nullopt;
    std::vector<Witness> all=strong;
    for(const auto& a:ambiguous){
        const auto pred=d4e::expected(a.ref,reference_total,query_total);
        const auto exact=static_cast<std::int64_t>(pred)+median;
        if(exact<0 || static_cast<std::uint64_t>(exact)>query_total-cfg.probe_bases)continue;
        // Only the trajectory supported by unique anchors is tested. A
        // high-scoring repeat at an unrelated locus receives no support.
        const auto target=static_cast<std::uint64_t>(exact);
        if(target<query_chunk_from || target-query_chunk_from>query_chunk.size()-cfg.probe_bases)continue;
        const auto probe=ref_window.substr(static_cast<std::size_t>(a.ref-ref_from),cfg.probe_bases);
        const int sc=d4e::score(probe,query_chunk.substr(
                 static_cast<std::size_t>(target-query_chunk_from),cfg.probe_bases));
        if(sc<static_cast<int>(high_score) || sc<static_cast<int>(a.best)-static_cast<int>(cfg.ambiguity_margin))continue;
        all.push_back({a.ref,target,static_cast<unsigned>(sc)});
    }
    if(all.size()<cfg.min_witnesses || all.size()==strong.size())return std::nullopt;
    std::sort(all.begin(),all.end(),[](const Witness& x,const Witness& y){return x.ref<y.ref;});
    for(std::size_t i=1;i<all.size();++i)
        if(all[i].ref<=all[i-1].ref || all[i].query<=all[i-1].query)return std::nullopt;
    if(all.back().ref-all.front().ref<ref_window.size()/2)return std::nullopt;
    const auto base_from=d4e::expected(ref_from,reference_total,query_total);
    const auto base_to=d4e::expected(ref_from+ref_window.size(),reference_total,query_total);
    auto shift=[&](std::uint64_t v)->std::uint64_t {
        const auto x=static_cast<std::int64_t>(v)+median;
        return x<0?0:std::min<std::uint64_t>(static_cast<std::uint64_t>(x),query_total);
    };
    const auto from=std::max(query_cursor,shift(base_from));
    const auto to=shift(base_to);
    if(to<=from || to-from>100000)return std::nullopt;
    unsigned min_ident=1000;
    for(const auto& w:all)
        min_ident=std::min(min_ident,static_cast<unsigned>(1000ULL*w.matches/cfg.probe_bases));
    return Interval{from,to,static_cast<unsigned>(all.size()),min_ident};
}
}
