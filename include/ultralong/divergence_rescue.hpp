#pragma once
// HAlign-4 5D.4E: optional, evidence-gated, reference-coordinate window recruitment.
// This creates ONLY candidate windows. Existing local planner/abPOA/postcheck
// remains the authority for admitting a query to the final MSA.
// No oracle or synthetic lineage data may enter these calculations.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace ultralong::divergence_rescue {
struct Interval {
    std::uint64_t from=0, to=0;
    unsigned witnesses=0;
    unsigned best_min_identity_milli=0;
};
struct Settings {
    std::size_t probe_bases=192;
    unsigned probes=7;
    std::uint64_t search_radius=4096;
    std::uint64_t diagonal_tolerance=1024;
    // Threshold 74/192, approximately 38.5% identity; a hypothesis test,
    // NOT a global biological homology threshold.
    unsigned min_matches=74;
    unsigned min_witnesses=5;
    unsigned ambiguity_margin=5;
};

inline std::uint64_t expected(std::uint64_t ref_pos,
                              std::uint64_t ref_total,
                              std::uint64_t query_total) {
    if(!ref_total)return 0;
    return static_cast<std::uint64_t>(
        (static_cast<long double>(ref_pos)*query_total)/ref_total);
}
inline bool dna(char c){return c=='A'||c=='C'||c=='G'||c=='T';}
inline int score(std::string_view a,std::string_view b) {
    int n=0;
    for(std::size_t j=0;j<a.size();++j)
        if(dna(a[j]) && a[j]==b[j])++n;
    return n;
}
inline bool informative(std::string_view v) {
    std::size_t count[4]{};
    for(char c:v){
        if(c=='A')++count[0];else if(c=='C')++count[1];
        else if(c=='G')++count[2];else if(c=='T')++count[3];
        else return false;
    }
    const auto biggest=*std::max_element(std::begin(count),std::end(count));
    const auto smallest=*std::min_element(std::begin(count),std::end(count));
    return biggest<=v.size()*55/100 && smallest>=v.size()/12;
}
struct Witness {std::uint64_t ref,query;unsigned matches;};

// query_chunk must cover the predicted normalized position +/- search_radius.
// The caller supplies a bounded <=100kb slice, never an entire ultralong read.
inline std::optional<Interval> seek(std::string_view reference_window,
                                   std::string_view query_chunk,
                                   std::uint64_t query_chunk_from,
                                   std::uint64_t ref_from,
                                   std::uint64_t reference_total,
                                   std::uint64_t query_total,
                                   std::uint64_t query_cursor,
                                   Settings cfg={}) {
    if(!reference_total || !query_total || !cfg.probe_bases || cfg.probes<5 ||
       reference_window.size()<cfg.probe_bases*2 || query_chunk.size()<cfg.probe_bases ||
       cfg.min_matches>cfg.probe_bases || cfg.min_witnesses>cfg.probes ||
       cfg.min_witnesses<3 || query_chunk.size()>100000 ||
       ref_from>reference_total || reference_window.size()>reference_total-ref_from ||
       query_chunk_from>query_total || query_chunk.size()>query_total-query_chunk_from)
        return std::nullopt;
    const std::size_t max_ref_start=reference_window.size()-cfg.probe_bases;
    std::vector<Witness> candidate;
    for(unsigned i=0;i<cfg.probes;++i){
        // Evenly distributed probes; their positions are input-independent.
        const std::size_t p=(max_ref_start*i)/(cfg.probes-1);
        const auto ref=reference_window.substr(p,cfg.probe_bases);
        if(!informative(ref))continue;
        const auto absolute_ref=ref_from+p;
        const std::uint64_t pred=expected(absolute_ref,reference_total,query_total);
        const auto q_first=pred>cfg.search_radius?pred-cfg.search_radius:0;
        const auto q_last=std::min(query_total-cfg.probe_bases,
                    pred>std::numeric_limits<std::uint64_t>::max()-cfg.search_radius ?
                    query_total : pred+cfg.search_radius);
        int best=-1;
        std::uint64_t best_pos=0;
        for(std::uint64_t q=q_first;q<=q_last;++q){
            if(q<query_chunk_from || q-query_chunk_from>query_chunk.size()-cfg.probe_bases)continue;
            const int matches=score(ref,query_chunk.substr(
                  static_cast<std::size_t>(q-query_chunk_from),cfg.probe_bases));
            if(matches>best){best=matches;best_pos=q;}
        }
        if(best<static_cast<int>(cfg.min_matches))continue;
        // Disallow near-ties from distant repeats or unrelated decoy loci.
        int distant_best=-1;
        for(std::uint64_t q=q_first;q<=q_last;++q){
            if(q<query_chunk_from || q-query_chunk_from>query_chunk.size()-cfg.probe_bases)continue;
            const auto dist=q>best_pos?q-best_pos:best_pos-q;
            if(dist<cfg.probe_bases)continue;
            const int matches=score(ref,query_chunk.substr(
                  static_cast<std::size_t>(q-query_chunk_from),cfg.probe_bases));
            if(matches>distant_best)distant_best=matches;
        }
        if(distant_best>=best-static_cast<int>(cfg.ambiguity_margin))continue;
        candidate.push_back({absolute_ref,best_pos,static_cast<unsigned>(best)});
    }
    if(candidate.size()<cfg.min_witnesses)return std::nullopt;
    // Require a consistent diagonal lane, monotone in both coordinate systems.
    // A voting consensus protects against a fortuitously strong isolated match.
    std::size_t strongest=0;
    std::vector<Witness> accepted;
    for(const auto& pivot:candidate){
        std::vector<Witness> chain;
        const std::int64_t pivot_delta=static_cast<std::int64_t>(pivot.query)-
            static_cast<std::int64_t>(expected(pivot.ref,reference_total,query_total));
        for(const auto& w:candidate){
            const std::int64_t delta=static_cast<std::int64_t>(w.query)-
                static_cast<std::int64_t>(expected(w.ref,reference_total,query_total));
            const auto difference=delta>pivot_delta?delta-pivot_delta:pivot_delta-delta;
            if(static_cast<std::uint64_t>(difference)>cfg.diagonal_tolerance)continue;
            if(!chain.empty() && w.query<=chain.back().query)continue;
            chain.push_back(w);
        }
        if(chain.size()>strongest){strongest=chain.size();accepted=std::move(chain);}
    }
    if(accepted.size()<cfg.min_witnesses)return std::nullopt;
    if(accepted.back().ref-accepted.front().ref < reference_window.size()/2)
        return std::nullopt;
    std::vector<std::int64_t> deltas;
    for(const auto& w:accepted)
        deltas.push_back(static_cast<std::int64_t>(w.query)-
                         static_cast<std::int64_t>(expected(w.ref,reference_total,query_total)));
    std::sort(deltas.begin(),deltas.end());
    const auto offset=deltas[deltas.size()/2];
    const auto base_from=expected(ref_from,reference_total,query_total);
    const auto base_to=expected(ref_from+reference_window.size(),reference_total,query_total);
    const auto shift=[](std::uint64_t p,std::int64_t d,std::uint64_t limit) {
        const auto v=static_cast<std::int64_t>(p)+d;
        return v<0?std::uint64_t(0):std::min<std::uint64_t>(static_cast<std::uint64_t>(v),limit);
    };
    const auto from=std::max(query_cursor,shift(base_from,offset,query_total));
    const auto to=shift(base_to,offset,query_total);
    if(to<=from || to-from>100000)return std::nullopt;
    unsigned min_ident=1000;
    for(const auto& w:accepted)
        min_ident=std::min(min_ident,static_cast<unsigned>(1000ULL*w.matches/cfg.probe_bases));
    return Interval{from,to,static_cast<unsigned>(accepted.size()),min_ident};
}
} // namespace ultralong::divergence_rescue
