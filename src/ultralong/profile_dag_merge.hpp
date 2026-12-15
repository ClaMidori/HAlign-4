#pragma once
// HAlign-4 v3.3i experimental, opt-in: add links to an existing rectangular
// multiple alignment without breaking any of its existing paired columns.
// The old alignment columns are vertices in a directed partial-order graph.
// Each read contributes directed edges between its consecutive residues.
// Proposed links merge vertices only when their read occupancies are disjoint.
// A topological sort must succeed before any change is published.
// This header has no dependency on alignment libraries or benchmark data.
#include <algorithm>
#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ultralong { namespace profile_dag {
using Col = std::uint32_t;
struct Result {
    bool accepted=false;
    std::uint64_t merged_columns=0;
    std::uint64_t added_residue_pairs=0;
    std::string reason;
    std::vector<std::string> rows;
};
inline Result reconcile(const std::vector<std::string>& original,
                        const std::vector<std::pair<Col,Col>>& links,
                        std::size_t max_columns=20000000){
    Result out;
    const auto n=original.size();
    if(n<2 || n>63){out.reason="READ_COUNT_UNSUPPORTED";return out;}
    const std::size_t w=original.front().size();
    if(w==0 || w>max_columns || w>=std::numeric_limits<Col>::max()){
        out.reason="WIDTH_OUTSIDE_CAP";return out;
    }
    for(const auto& row:original)
        if(row.size()!=w){out.reason="NONRECTANGULAR_INPUT";return out;}
    if(links.empty()){out.reason="NO_LINKS";return out;}
    std::vector<Col> parent(w);
    std::vector<std::uint64_t> mask(w,0);
    for(std::size_t c=0;c<w;++c){
        parent[c]=static_cast<Col>(c);
        for(std::size_t r=0;r<n;++r)
            if(original[r][c]!='-') mask[c]|=(std::uint64_t(1)<<r);
    }
    const auto find=[&](Col c){
        while(parent[c]!=c){parent[c]=parent[parent[c]];c=parent[c];}
        return c;
    };
    std::uint64_t unions=0, new_pairs=0;
    for(const auto& link:links){
        if(link.first>=w || link.second>=w){out.reason="LINK_OUT_OF_BOUNDS";return out;}
        Col a=find(link.first),b=find(link.second);
        if(a==b)continue;
        if(mask[a]&mask[b]){out.reason="ROW_OCCUPANCY_CONFLICT";return out;}
        const unsigned ca=static_cast<unsigned>(__builtin_popcountll(mask[a]));
        const unsigned cb=static_cast<unsigned>(__builtin_popcountll(mask[b]));
        new_pairs+=static_cast<std::uint64_t>(ca)*cb;
        if(a>b)std::swap(a,b);
        parent[b]=a;mask[a]|=mask[b];
        ++unions;
    }
    if(!unions){out.reason="NOTHING_NEW";return out;}
    // Build per-read precedence graph on ORIGINAL residue order. Old co-column
    // residue-pair relations are atomic and cannot be split by this operation.
    std::vector<std::pair<Col,Col>> edges;
    std::size_t bases=0;
    for(const auto& row:original)
        bases+=static_cast<std::size_t>(std::count_if(row.begin(),row.end(),[](char c){return c!='-';}));
    edges.reserve(bases);
    for(const auto& row:original){
        Col prev=std::numeric_limits<Col>::max();
        for(std::size_t c=0;c<w;++c){
            if(row[c]=='-')continue;
            const Col cur=find(static_cast<Col>(c));
            if(prev!=std::numeric_limits<Col>::max()){
                if(prev==cur){out.reason="SAME_READ_COLLAPSED";return out;}
                edges.emplace_back(prev,cur);
            }
            prev=cur;
        }
    }
    std::sort(edges.begin(),edges.end());
    edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    std::vector<Col> indegree(w,0),offset(w+1,0);
    for(const auto& e:edges){++indegree[e.second];++offset[e.first+1];}
    for(std::size_t c=1;c<=w;++c)offset[c]+=offset[c-1];
    std::vector<Col> destinations;
    destinations.reserve(edges.size());
    for(const auto& e:edges)destinations.push_back(e.second);
    // Priority queue retains the original total column order whenever
    // constraints do not require moving it.
    std::priority_queue<Col,std::vector<Col>,std::greater<Col>> ready;
    std::size_t nodes=0;
    for(std::size_t c=0;c<w;++c)
        if(find(static_cast<Col>(c))==c){
            ++nodes;
            if(!indegree[c])ready.push(static_cast<Col>(c));
        }
    std::vector<Col> order;
    order.reserve(nodes);
    while(!ready.empty()){
        const Col node=ready.top();ready.pop();order.push_back(node);
        for(Col j=offset[node];j<offset[node+1];++j)
            if(--indegree[destinations[j]]==0)ready.push(destinations[j]);
    }
    if(order.size()!=nodes){out.reason="PRECEDENCE_CYCLE";return out;}
    // For each merged vertex, retain all old members in a single column.
    // This cannot delete old co-column residue pairs or reorder read DNA.
    std::vector<Col> rank(w,0);
    for(std::size_t i=0;i<order.size();++i)rank[order[i]]=static_cast<Col>(i);
    out.rows.assign(n,std::string(order.size(),'-'));
    for(std::size_t c=0;c<w;++c){
        const Col target=rank[find(static_cast<Col>(c))];
        for(std::size_t r=0;r<n;++r){
            const char base=original[r][c];
            if(base=='-')continue;
            if(out.rows[r][target]!='-'){out.reason="DUPLICATE_RESIDUE_IN_COLUMN";out.rows.clear();return out;}
            out.rows[r][target]=base;
        }
    }
    for(std::size_t r=0;r<n;++r){
        std::string before,after;
        before.reserve(original[r].size());after.reserve(original[r].size());
        for(char c:original[r])if(c!='-')before.push_back(c);
        for(char c:out.rows[r])if(c!='-')after.push_back(c);
        if(before!=after){out.reason="DNA_OR_ORDER_CHANGED";out.rows.clear();return out;}
    }
    out.accepted=true;
    out.merged_columns=unions;
    out.added_residue_pairs=new_pairs;
    out.reason="ACCEPTED";
    return out;
}
}} // namespace ultralong::profile_dag
