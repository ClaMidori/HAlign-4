#pragma once
// Experimental high-identity local rescue for HAlign-4 5D.4R.
// Not an ancestry oracle. Requires independent unique distributed exact seeds.
#include <cstddef>
#include <string>
#include <string_view>

namespace ultralong::high_identity_local {
inline bool supported(std::string_view ref_fragment,
                      std::string_view query_fragment,
                      std::string_view ref_window,
                      std::string_view query_window,
                      std::size_t ref_offset,
                      std::size_t query_offset) {
    const std::size_t n = ref_fragment.size();
    if (n < 1000 || n != query_fragment.size() ||
        ref_offset > ref_window.size() || query_offset > query_window.size() ||
        n > ref_window.size()-ref_offset || n > query_window.size()-query_offset)
        return false;
    std::size_t mismatches = 0;
    for (std::size_t k=0;k<n;++k) {
        const char a = ref_fragment[k], b = query_fragment[k];
        if ((a!='A'&&a!='C'&&a!='G'&&a!='T') ||
            (b!='A'&&b!='C'&&b!='G'&&b!='T')) return false;
        if (a!=b && ++mismatches>n/200) return false; // at least 99.5% identity
    }
    constexpr std::size_t K=31;
    unsigned independent=0;
    // Check seven distributed exact 31-mers. Require at least three *unique*
    // anchors in each complete local window, at their proposed coordinates.
    for (unsigned i=1;i<=7;++i) {
        const std::size_t offset=(n-K)*i/8;
        const auto seed=ref_fragment.substr(offset,K);
        if (seed!=query_fragment.substr(offset,K)) continue;
        const auto rp=ref_offset+offset, qp=query_offset+offset;
        if (ref_window.find(seed)!=rp || ref_window.find(seed,rp+1)!=std::string_view::npos)
            continue;
        if (query_window.find(seed)!=qp || query_window.find(seed,qp+1)!=std::string_view::npos)
            continue;
        ++independent;
    }
    return independent>=3;
}
} // namespace ultralong::high_identity_local
