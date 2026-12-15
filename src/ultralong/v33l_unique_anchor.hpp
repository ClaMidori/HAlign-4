#pragma once
// HAlign-4 v3.3L opt-in, oracle-free exact anchor evidence.
// Biological claims are NOT inferred from exact seeds alone.
#include <algorithm>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace ultralong { namespace v33l_anchor {
struct Anchor { std::uint64_t a=0,b=0; };
struct Bounds { std::uint64_t a0=0,a1=0,b0=0,b1=0; };
inline bool dna31(const std::string& s,std::size_t pos){
    if(pos+31>s.size())return false;
    for(std::size_t i=0;i<31;++i)
        if(s[pos+i]!='A' && s[pos+i]!='C' && s[pos+i]!='G' && s[pos+i]!='T')return false;
    return true;
}
// Both occurrences are unique over their ENTIRE genomes (not just the event).
// The candidate's target range must contain the entire k-mer. No interpolation
// is permitted between anchors; the DAG must independently validate links.
inline std::vector<Anchor> unique_chain(const std::string& a,const std::string& b,
                                         Bounds x,std::size_t max_probes=256){
    std::vector<Anchor> out;
    if(x.a0>=x.a1 || x.b0>=x.b1 || x.a1>a.size() || x.b1>b.size() ||
       x.a1-x.a0<31 || x.b1-x.b0<31 || !max_probes)return out;
    const std::uint64_t span=x.a1-x.a0;
    const std::uint64_t stride=std::max<std::uint64_t>(31,(span+max_probes-1)/max_probes);
    std::vector<Anchor> found;
    for(std::uint64_t i=x.a0;i<=x.a1-31;){
        if(dna31(a,static_cast<std::size_t>(i))){
            const std::string mer=a.substr(static_cast<std::size_t>(i),31);
            const auto first=a.find(mer);
            if(first==i && a.find(mer,first+1)==std::string::npos){
                const auto j=b.find(mer);
                if(j!=std::string::npos && j>=x.b0 && j<=x.b1-31 &&
                   b.find(mer,j+1)==std::string::npos){
                    found.push_back({i,static_cast<std::uint64_t>(j)});
                }
            }
        }
        if(x.a1-31-i<stride)break;
        i+=stride;
    }
    // Require a monotone, non-overlapping chain; crossings are never repaired
    // through guesswork. Here each incompatible candidate is skipped.
    for(const auto& h:found)
        if(out.empty() || (h.a>=out.back().a+31 && h.b>=out.back().b+31))
            out.push_back(h);
    return out;
}
}} // namespace ultralong::v33l_anchor
