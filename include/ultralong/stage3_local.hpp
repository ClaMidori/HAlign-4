#pragma once
// HAlign-4 stage 3. Local, opt-in alignment alternatives; no DNA mutation.
// A context is an addressable original-DNA span, never a physical cut.
#include "align/native_msa.hpp"
#include "ultralong/macro_block_feedback.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string_view>
#include <vector>

namespace ultralong::stage3_local {
using Pos=std::uint64_t;

// Split only the virtual OPERATION into bounded contiguous work units.
// No persisted partition of original sequences. Respect min chunk for gate.
inline std::vector<std::pair<Pos,Pos>> logical_parts(Pos from,Pos to,Pos max_bases,
                                                      Pos min_bases=1024){
    if(to<=from || max_bases<min_bases || min_bases==0)return {};
    const Pos n=to-from;
    if(n<=max_bases)return {{from,to}};
    const Pos k=1+(n-1)/max_bases;
    if(k>n/min_bases)return {}; // no feasible partition without tiny tail
    std::vector<std::pair<Pos,Pos>> parts;
    if(k>1000000)return {};
    for(Pos i=0;i<k;++i){
        const Pos begin=from+(n*i)/k;
        const Pos end=from+(n*(i+1))/k;
        if(end-begin<min_bases || end-begin>max_bases)return {};
        parts.emplace_back(begin,end);
    }
    return parts;
}

inline std::uint64_t fmalign2_pair_cost(const native_msa::Alignment& msa){
    if(msa.rows.size()!=2 || !msa.columns ||
       msa.rows[0].bases.size()!=msa.columns ||
       msa.rows[1].bases.size()!=msa.columns)
        return std::numeric_limits<std::uint64_t>::max();
    std::uint64_t cost=0;
    for(std::size_t i=0;i<msa.columns;++i){
        const char a=msa.rows[0].bases[i],b=msa.rows[1].bases[i];
        // FMAlign2 sp.py convention: mismatch 1, match 0, gap/N 2,
        // including gap-gap. Must match SP1 evaluation protocol.
        if(a=='-' || b=='-' || a=='N' || b=='N')cost+=2;
        else if(a!=b)cost+=1;
    }
    return cost;
}

inline std::size_t paired(const native_msa::Alignment& msa){
    if(msa.rows.size()!=2 || msa.rows[0].bases.size()!=msa.columns ||
       msa.rows[1].bases.size()!=msa.columns)return 0;
    std::size_t n=0;
    for(std::size_t c=0;c<msa.columns;++c)
        if(msa.rows[0].bases[c]!='-' && msa.rows[1].bases[c]!='-')++n;
    return n;
}

struct DirectAlternative {
    native_msa::Alignment msa;
    std::uint64_t baseline_sp=0,proposal_sp=0;
    std::size_t baseline_paired=0,proposal_paired=0;
    std::size_t witnesses=0;
};

// Full-length original coordinate hypothesis + independent distributed unique
// seeds + high identity. This is intentionally conservative and two-way only.
// The reference/query views may represent DIFFERENT original-coordinate spans.
inline std::optional<DirectAlternative> guarded_direct(
    const native_msa::Alignment& existing,
    std::string_view ref_window,std::string_view query_window,
    Pos ref_local_from,Pos query_local_from,
    std::string_view ref_id,std::string_view query_id,
    std::size_t n,std::size_t max_local){
    if(n<1024 || n>12000 || n>max_local ||
       ref_local_from>ref_window.size() || query_local_from>query_window.size() ||
       n>ref_window.size()-ref_local_from || n>query_window.size()-query_local_from ||
       existing.rows.size()!=2)return std::nullopt;
    const auto check=macro_block_feedback::validate(ref_window,query_window,
        ref_local_from,ref_local_from+n,query_local_from);
    if(!check.safe)return std::nullopt;
    native_msa::Alignment direct;
    direct.rows={
        {std::string(ref_id),std::string(ref_window.substr(ref_local_from,n))},
        {std::string(query_id),std::string(query_window.substr(query_local_from,n))}
    };
    direct.columns=n;
    const auto base_sp=fmalign2_pair_cost(existing);
    const auto direct_sp=fmalign2_pair_cost(direct);
    const auto base_paired=paired(existing);
    if(direct_sp>=base_sp || n<base_paired)return std::nullopt;
    return DirectAlternative{std::move(direct),base_sp,direct_sp,base_paired,n,check.witnesses};
}
}
