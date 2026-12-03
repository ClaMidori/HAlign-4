#pragma once
// 5D.4U: reversible, overlapping virtual macrocontext proposals.
// NO physical cutting, NO alteration of the MSA, and NO ancestral truth.
// Online views may be revised by *accepted* local block evidence. Output
// intervals are hypotheses and must not be used as verified homology.
#include "ultralong/macrosegments.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace ultralong::virtual_macrocontexts {
using Pos=macrosegments::Pos;
struct Settings {
    Pos preferred=100000;
    Pos maximum=1000000;
    Pos minimum=100000;
    Pos tolerable_overlap=8192;
};
struct LocalEvidence {Pos ref_from=0,ref_to=0,q_from=0,q_to=0;};
struct Projection {
    bool present=false;
    bool partial=true;
    Pos from=0,to=0,supported_windows=0,accepted_windows=0,accepted_bases=0;
};
struct View {
    Pos pivot_window=0,ref_from=0,ref_to=0,first_window=0,last_window=0;
    Pos candidate_count=0;
    bool short_exception=false;
    std::vector<Projection> reads;
};
inline void validate(Settings s) {
    if(s.minimum<100000 || s.preferred<s.minimum || s.maximum<s.preferred ||
       s.maximum>1000000 || s.tolerable_overlap>65536)
        throw std::invalid_argument("virtual macro sizes must respect 100kb..1Mb");
}
class Planner {
public:
    Planner(const macrosegments::Plan& p,std::vector<macrosegments::Read> reads,Settings settings={})
        : windows_(p.windows),reads_(std::move(reads)),s_(settings) {
        validate(s_);
        if(reads_.size()<2 || reads_.size()>8 || windows_.empty())
            throw std::invalid_argument("virtual macro expects 2..8 reads and windows");
        observations_.resize(windows_.size());
        for(auto& per_window:observations_)per_window.resize(reads_.size()-1);
        if(windows_.front().from!=0 || windows_.back().to!=reads_[0].length)
            throw std::invalid_argument("virtual macro window/reference mismatch");
        for(std::size_t i=0;i<windows_.size();++i){
            if(windows_[i].reads.size()!=reads_.size()-1 ||
               (i && windows_[i-1].to!=windows_[i].from) ||
               windows_[i].from>=windows_[i].to ||
               windows_[i].to-windows_[i].from>65536)
                throw std::invalid_argument("virtual macro invalid window plan");
        }
    }
    // Compute online views at each actual processing step. This function
    // creates *no slices* and does not change window/lane decisions.
    const View& enter_window(std::size_t zero_based) {
        if(zero_based!=online_.size() || zero_based>=windows_.size())
            throw std::logic_error("virtual macro unexpected processing order");
        online_.push_back(propose(zero_based));
        return online_.back();
    }
    // Record only already-published local blocks, not hypothetical evidence.
    // Chosen order is identical to the native local alignment row order.
    void observe(std::size_t window,
                 const std::vector<std::size_t>& chosen,
                 const std::vector<Pos>& begins,
                 const std::vector<Pos>& ends,
                 Pos ref_from,Pos ref_to) {
        if(window>=online_.size() || window>=windows_.size() ||
           chosen.empty() || begins.size()!=chosen.size() || ends.size()!=chosen.size() ||
           chosen[0]!=0 || begins[0]!=ref_from || ends[0]!=ref_to ||
           ref_from< windows_[window].from || ref_to>windows_[window].to ||
           ref_from>=ref_to)
            throw std::invalid_argument("virtual macro invalid accepted block");
        for(std::size_t j=1;j<chosen.size();++j){
            const auto r=chosen[j];
            if(r==0 || r>=reads_.size() || begins[j]>=ends[j] || ends[j]>reads_[r].length)
                throw std::invalid_argument("virtual macro invalid accepted query range");
            auto& row=observations_[window][r-1];
            if(!row.empty() && (ref_from<row.back().ref_to || begins[j]<row.back().q_to))
                throw std::invalid_argument("virtual macro accepted observations not monotone");
            row.push_back({ref_from,ref_to,begins[j],ends[j]});
        }
    }
    const std::vector<View>& online_views()const{return online_;}
    // Read-only accepted-block history; candidates are never promoted to evidence.
    const auto& observations()const{return observations_;}
    std::vector<View> revised_views()const{
        if(online_.size()!=windows_.size())
            throw std::logic_error("virtual macro not all windows processed");
        std::vector<View> result;
        result.reserve(windows_.size());
        for(std::size_t i=0;i<windows_.size();++i)result.push_back(propose(i));
        return result;
    }
    static bool changed(const View& a,const View& b){
        if(a.ref_from!=b.ref_from || a.ref_to!=b.ref_to ||
           a.first_window!=b.first_window || a.last_window!=b.last_window ||
           a.reads.size()!=b.reads.size())return true;
        for(std::size_t r=0;r<a.reads.size();++r){
            const auto& x=a.reads[r];const auto& y=b.reads[r];
            if(x.present!=y.present || x.from!=y.from || x.to!=y.to ||
               x.partial!=y.partial || x.supported_windows!=y.supported_windows ||
               x.accepted_windows!=y.accepted_windows || x.accepted_bases!=y.accepted_bases)
                return true;
        }
        return false;
    }
    void write(const std::filesystem::path& path) const {
        auto final=revised_views();
        if(std::filesystem::exists(path))
            throw std::runtime_error("virtual macro destination already exists");
        std::ofstream out(path,std::ios::binary|std::ios::trunc);
        if(!out)throw std::runtime_error("cannot create virtual macro report");
        out<<"# 5D.4U overlapping REVISIONABLE coordinate hypotheses; NOT ancestral truth; DOES NOT CHANGE MSA\n";
        out<<"phase\tpivot_window\tcontext_ref_from\tcontext_ref_to\tcontext_ref_bp\tfirst_window\tlast_window\tread_id\tquery_from_est\tquery_to_est\tsupported_windows\taccepted_windows\taccepted_bp\tprojection_status\trevised\n";
        for(std::size_t i=0;i<online_.size();++i){
            const bool update=changed(online_[i],final[i]);
            for(int phase=0;phase<2;++phase){
                const View& v=phase?final[i]:online_[i];
                for(std::size_t r=0;r<reads_.size();++r){
                    out<<(phase?"REVISED":"ONLINE")<<'\t'<<v.pivot_window<<'\t'
                       <<v.ref_from<<'\t'<<v.ref_to<<'\t'<<v.ref_to-v.ref_from<<'\t'
                       <<v.first_window<<'\t'<<v.last_window<<'\t'<<reads_[r].id<<'\t';
                    if(r==0){
                        out<<v.ref_from<<'\t'<<v.ref_to<<"\t0\t0\t0\tREFERENCE_CONTEXT\t"<<(update?1:0)<<'\n';
                    }else{
                        const auto& q=v.reads[r-1];
                        if(q.present)out<<q.from<<'\t'<<q.to;
                        else out<<"NA\tNA";
                        out<<'\t'<<q.supported_windows<<'\t'<<q.accepted_windows<<'\t'
                           <<q.accepted_bases<<'\t'
                           <<(!q.present?"UNRESOLVED":q.partial?"PARTIAL_HYPOTHESIS":"CANDIDATE_SPAN_NOT_VERIFIED")
                           <<'\t'<<(update?1:0)<<'\n';
                    }
                }
            }
        }
        out.flush();if(!out)throw std::runtime_error("virtual macro write failed");
    }
private:
    struct Span {std::size_t first=0,last=0;}; // inclusive window indices
    std::vector<Span> spans_for(std::size_t pivot)const{
        std::vector<Span> result;
        const Pos cap=reads_[0].length;
        const std::array<Pos,4> goals{s_.preferred,250000,500000,s_.maximum};
        for(const auto goal:goals){
            const Pos target=std::min(goal,cap);
            std::size_t left=pivot,right=pivot;
            // Expand toward the smaller neighbor distance, varying context
            // across positions; context views can overlap arbitrarily.
            while(windows_[right].to-windows_[left].from<target){
                bool can_left=left>0 && windows_[right].to-windows_[left-1].from<=s_.maximum;
                bool can_right=right+1<windows_.size() && windows_[right+1].to-windows_[left].from<=s_.maximum;
                if(!can_left && !can_right)break;
                if(can_left && (!can_right || (pivot-left)<(right-pivot)))--left;
                else ++right;
            }
            if(windows_[right].to-windows_[left].from>s_.maximum)
                throw std::logic_error("virtual macro exceeded max");
            const Span span{left,right};
            if(std::find_if(result.begin(),result.end(),[&](const Span& s){
               return s.first==span.first && s.last==span.last;})==result.end())result.push_back(span);
        }
        return result;
    }
    Projection project(Span span,std::size_t read)const{
        // Each sequence has its own projected interval, collected only from
        // actual accepted blocks or native staged candidate estimates.
        // Missing support is not filled by same-coordinate guesses.
        Projection out;
        Pos last_start=0,last_end=0;
        bool has_prev=false,contiguous=true;
        std::size_t first_support=windows_.size(),last_support=0;
        for(std::size_t i=span.first;i<=span.last;++i){
            const auto& obs=observations_[i][read];
            bool have=false,accepted=false;
            Pos start=0,end=0,bases=0;
            if(!obs.empty()){
                start=obs.front().q_from;end=obs.back().q_to;
                for(const auto& e:obs)bases+=e.ref_to-e.ref_from;
                have=true;accepted=true;
            }else if(windows_[i].reads[read].present){
                const auto& c=windows_[i].reads[read];
                start=c.from;end=c.to;have=true;
            }
            if(!have){if(out.present)contiguous=false;continue;}
            if(has_prev && (start<last_start || end<=last_end ||
               (last_end>start && last_end-start>s_.tolerable_overlap)))
                return Projection{}; // conflict: don't invent homology
            if(!out.present){out.from=start;out.to=end;first_support=i;out.present=true;}
            else out.to=end;
            ++out.supported_windows;
            if(accepted){++out.accepted_windows;out.accepted_bases+=bases;}
            last_start=start;last_end=end;has_prev=true;last_support=i;
        }
        out.partial= !out.present || !contiguous ||
            first_support!=span.first || last_support!=span.last ||
            out.supported_windows != span.last-span.first+1;
        if(out.present && (out.from>=out.to || out.to>reads_[read+1].length ||
           out.to-out.from>s_.maximum))return Projection{};
        return out;
    }
    View propose(std::size_t pivot)const{
        if(pivot>=windows_.size())throw std::out_of_range("macro pivot window");
        std::optional<View> best;
        std::int64_t bestscore=std::numeric_limits<std::int64_t>::min();
        for(const auto span:spans_for(pivot)){
            View v;v.pivot_window=windows_[pivot].id;
            v.first_window=windows_[span.first].id;v.last_window=windows_[span.last].id;
            v.ref_from=windows_[span.first].from;v.ref_to=windows_[span.last].to;
            v.short_exception=v.ref_to-v.ref_from<s_.minimum;
            v.reads.reserve(reads_.size()-1);
            Pos support=0,accepted=0;
            for(std::size_t r=0;r+1<reads_.size();++r){
                auto q=project(span,r);
                support+=q.supported_windows;accepted+=q.accepted_windows;
                v.reads.push_back(q);
            }
            const Pos width=span.last-span.first+1;
            // Prefer a compact context with dense evidence; grow only when
            // more neighboring support is worth the additional uncertainty.
            const std::int64_t density=static_cast<std::int64_t>(
                (100*support)/(width*(reads_.size()-1)));
            const std::int64_t accepted_density=static_cast<std::int64_t>(
                (100*accepted)/(width*(reads_.size()-1)));
            const std::int64_t enlargement=static_cast<std::int64_t>(
                (v.ref_to-v.ref_from>s_.preferred?
                 (v.ref_to-v.ref_from-s_.preferred)/20000:0));
            const auto score=density*4+accepted_density*2-enlargement;
            if(!best || score>bestscore || (score==bestscore &&
                v.ref_to-v.ref_from<best->ref_to-best->ref_from)){
                bestscore=score;best=std::move(v);
            }
        }
        return *best;
    }
    std::vector<macrosegments::Window> windows_;
    std::vector<macrosegments::Read> reads_;
    Settings s_;
    std::vector<std::vector<std::vector<LocalEvidence>>> observations_;
    std::vector<View> online_;
};
} // namespace ultralong::virtual_macrocontexts
