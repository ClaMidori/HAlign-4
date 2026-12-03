#pragma once
// PR 3D.4D.5C: estimated abPOA work budget (NOT a hard RSS limit).
// This header is deliberately independent of native_msa and of truth oracles.
#include <cstdint>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace ultralong::local_work_budget {
struct Estimate {
    std::uint64_t pair_cells = 0;
    std::uint64_t bases = 0;
    std::size_t max_row = 0;
    std::size_t rows = 0;
    bool overflow = false;
};

inline bool checked_add(std::uint64_t a, std::uint64_t b, std::uint64_t& out) {
    if (a > std::numeric_limits<std::uint64_t>::max()-b) return false;
    out = a+b;
    return true;
}
inline bool checked_mul(std::uint64_t a, std::uint64_t b, std::uint64_t& out) {
    if (a && b > std::numeric_limits<std::uint64_t>::max()/a) return false;
    out = a*b;
    return true;
}
// Pairwise product sum is a conservative signal of DP *work*, not a verified
// model of graph abPOA's actual allocation. No allocation occurs here.
template<class Rows>
Estimate estimate(const Rows& rows) {
    Estimate s; s.rows=rows.size();
    std::uint64_t prior=0;
    for (const auto& row : rows) {
        const auto n=static_cast<std::uint64_t>(row.bases.size());
        if (row.bases.size()>s.max_row) s.max_row=row.bases.size();
        std::uint64_t product=0;
        if (!checked_mul(n,prior,product) ||
            !checked_add(s.pair_cells,product,s.pair_cells) ||
            !checked_add(prior,n,prior)) {
            s.overflow=true;
            s.pair_cells=std::numeric_limits<std::uint64_t>::max();
            s.bases=s.pair_cells;
            return s;
        }
    }
    s.bases=prior;
    return s;
}
inline bool permitted(const Estimate& s,std::uint64_t cap) {
    return !s.overflow && (cap==0 || s.pair_cells<=cap);
}
}
