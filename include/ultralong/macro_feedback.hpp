#pragma once
// 5D.4V. Conservative alignment-feedback gate for accepted-coordinate context.
// Never infer an alignment from proportional positions or SP alone.
#include "ultralong/virtual_macrocontexts.hpp"
#include <algorithm>
#include <cstdint>
#include <optional>
#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace ultralong::macro_feedback {
using Pos=virtual_macrocontexts::Pos;
struct Prediction {
    Pos from=0,to=0;
    std::int64_t delta=0;
    std::size_t supporting_blocks=0;
};
struct Evidence {
    bool safe=false;
    std::size_t unique_witnesses=0;
    std::size_t matches=0;
    std::size_t mismatches=0;
};

// Only prior, already accepted local blocks, from the SAME virtual view.
// Never use prospective, candidate-only query projections as truth.
inline std::optional<Prediction> propose_from_accepted(
    const virtual_macrocontexts::Planner& planner,
    std::size_t pivot, std::size_t read,
    Pos ref_from,Pos ref_to,Pos query_cursor,Pos query_length) {
    const auto& views=planner.online_views();
    if(pivot>=views.size() || read==0 || ref_to<=ref_from ||
       ref_from < views[pivot].ref_from || ref_to>views[pivot].ref_to)
        return std::nullopt;
    const auto& view=views[pivot];
    const auto& observations=planner.observations();
    std::optional<std::int64_t> delta;
    std::size_t supports=0;
    Pos last_ref_end=0, first_ref_start=0;
    for(std::size_t wi=static_cast<std::size_t>(view.first_window-1);wi<pivot;++wi) {
        if(wi>=observations.size() || read>observations[wi].size())return std::nullopt;
        for(const auto& b:observations[wi][read-1]){
            if(b.ref_to>ref_from || b.ref_to<=b.ref_from || b.q_to<=b.q_from ||
               b.ref_to-b.ref_from != b.q_to-b.q_from)continue;
            const auto d=static_cast<std::int64_t>(b.q_from)-static_cast<std::int64_t>(b.ref_from);
            if(delta && *delta!=d)return std::nullopt;
            if(!delta){delta=d;first_ref_start=b.ref_from;}
            last_ref_end=b.ref_to;
            ++supports;
        }
    }
    if(!delta || supports<2 || last_ref_end>ref_from ||
       ref_from-last_ref_end>100000 || last_ref_end-first_ref_start<3000)
        return std::nullopt;
    const auto q0=static_cast<std::int64_t>(ref_from)+*delta;
    const auto q1=static_cast<std::int64_t>(ref_to)+*delta;
    if(q0<0 || q1<=q0 || static_cast<std::uint64_t>(q0)<query_cursor ||
       static_cast<std::uint64_t>(q1)>query_length)
        return std::nullopt;
    return Prediction{static_cast<Pos>(q0),static_cast<Pos>(q1),*delta,supports};
}

// Bounded, context-aware, two-sided independent validation. Exact witnesses
// must be unique in both *whole* virtual contexts, not just in the block.
inline Evidence validate(const std::string& ref_context,
                         const std::string& query_context,
                         Pos context_ref_from,Pos context_query_from,
                         Pos ref_from,Pos ref_to,Pos query_from,
                         Pos max_context=1000000) {
    Evidence e;
    const auto length=ref_to-ref_from;
    if(ref_to<=ref_from || length<1024 ||
       ref_context.empty() || query_context.empty() ||
       ref_context.size()>max_context || query_context.size()>max_context ||
       ref_from<context_ref_from || query_from<context_query_from)
        return e;
    const auto ro=ref_from-context_ref_from,qo=query_from-context_query_from;
    if(ro>ref_context.size() || qo>query_context.size() ||
       length>ref_context.size()-ro || length>query_context.size()-qo)return e;
    std::size_t first_unique=length,last_unique=0;
    std::uint8_t quarters=0;
    constexpr std::size_t K=31;
    // At most ~7800 probes for the largest allowed 1Mb context.
    const auto step=std::max<std::size_t>(89,static_cast<std::size_t>(length/256));
    for(std::size_t i=0;i<length;++i){
        const char a=ref_context[ro+i],b=query_context[qo+i];
        if((a!='A'&&a!='C'&&a!='G'&&a!='T') ||
           (b!='A'&&b!='C'&&b!='G'&&b!='T'))return e;
        if(a==b)++e.matches;else ++e.mismatches;
    }
    if(e.matches*1000 < length*995)return e;
    for(std::size_t i=0;i+K<=length;i+=step){
        const std::string_view seed(ref_context.data()+ro+i,K);
        if(std::string_view(query_context.data()+qo+i,K)!=seed)continue;
        const std::string_view r(ref_context),q(query_context);
        const auto rp=r.find(seed),qp=q.find(seed);
        if(rp!=ro+i || qp!=qo+i ||
           r.find(seed,rp+1)!=std::string_view::npos ||
           q.find(seed,qp+1)!=std::string_view::npos)continue;
        ++e.unique_witnesses;
        first_unique=std::min(first_unique,i);
        last_unique=std::max(last_unique,i);
        quarters|=static_cast<std::uint8_t>(1u << std::min<std::size_t>(3,4*i/length));
    }
    const int occupied=((quarters&1)!=0)+((quarters&2)!=0)+((quarters&4)!=0)+((quarters&8)!=0);
    e.safe=e.unique_witnesses>=3 && occupied>=2 && last_unique-first_unique>=length/2;
    return e;
}
} // namespace ultralong::macro_feedback
