#pragma once
// HAlign-4 5D.4T. Preliminary, evidence-constrained macrosegment scheduling.
// Every homology statement remains a hypothesis: no ancestral/oracle claims.
// No local MSA backend is changed. Boundaries use staged window candidates.
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace ultralong::macrosegments {
using Pos = std::uint64_t;
struct Read { std::string id; Pos length; };
struct Candidate { bool present=false; Pos from=0,to=0,anchors=0; };
struct Window { Pos id=0,from=0,to=0; std::vector<Candidate> reads; };
struct Segment { Pos id=0,from=0,to=0,first_window=0,last_window=0; std::vector<Candidate> reads;
                 std::vector<Pos> support_windows,anchor_counts; bool candidate=false,short_exception=false; };
struct Settings { Pos minimum=100000, target=262144, maximum=1000000; };
struct Plan { std::vector<Window> windows; std::vector<Segment> segments; std::vector<Pos> window_segment; };

inline std::vector<std::string> split(const std::string& s){
    std::vector<std::string> out; std::size_t pos=0;
    while(true){auto p=s.find('\t',pos);out.push_back(s.substr(pos,p==std::string::npos?p:p-pos));
        if(p==std::string::npos)break;pos=p+1;}
    return out;
}
inline Pos parse(const std::string& s){
    if(s.empty() || s.size()>20 || (s.size()>1 && s[0]=='0'))throw std::runtime_error("bad macro numeric field");
    Pos n=0;for(char c:s){if(c<'0'||c>'9'||n>(UINT64_MAX-static_cast<unsigned>(c-'0'))/10)
        throw std::runtime_error("bad macro numeric field");n=n*10+static_cast<unsigned>(c-'0');}
    return n;
}
inline void validate_settings(Settings s){
    if(s.minimum<100000 || s.maximum>1000000 || s.minimum>s.target ||
       s.target>s.maximum || s.maximum<s.minimum)
        throw std::invalid_argument("macro sizes require 100000 <= min <= target <= max <= 1000000");
}
inline std::vector<Window> read_staged_windows(const std::filesystem::path& path,
                                               const std::vector<Read>& reads){
    if(reads.size()<2 || reads.size()>8)throw std::invalid_argument("macro read count must be 2..8");
    std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("macro cannot open staged window plan");
    std::string line;
    if(!std::getline(in,line) || line!="# PR3D.4D.2 candidate-only, NO_MSA, NO_ORACLE, NO_VERIFIED_HOMOLOGY" ||
       !std::getline(in,line) || line!="window\tread_id\tref_start\tref_end\tquery_start_est\tquery_end_est\tanchors\tstatus")
        throw std::runtime_error("macro unexpected staged window schema");
    std::vector<Window> windows;
    Pos ref_cursor=0,win_idx=0;
    while(std::getline(in,line)){
        auto first=split(line);
        if(first.size()!=8 || first[1]!=reads[1].id || parse(first[0])!=win_idx+1)
            throw std::runtime_error("macro window index/read mismatch");
        const Pos from=parse(first[2]),to=parse(first[3]);
        if(from!=ref_cursor || to<=from || to>reads[0].length || to-from>65536)
            throw std::runtime_error("macro reference windows not contiguous/bounded");
        Window w;w.id=++win_idx;w.from=from;w.to=to;w.reads.resize(reads.size()-1);
        auto consume=[&](const std::vector<std::string>& r,std::size_t i){
            if(r.size()!=8 || r[1]!=reads[i].id || parse(r[0])!=w.id ||
               parse(r[2])!=from || parse(r[3])!=to)
                throw std::runtime_error("macro inconsistent query record");
            Candidate& c=w.reads[i-1];
            if(r[7]=="CANDIDATE_ONLY" || r[7]=="RESCUE_CANDIDATE_ONLY"){
                c.from=parse(r[4]);c.to=parse(r[5]);c.anchors=parse(r[6]);
                if(c.from>=c.to || c.to>reads[i].length || c.anchors<4)
                    throw std::runtime_error("macro invalid candidate projection");
                c.present=true;
            }else if(r[7].rfind("UNRESOLVED_",0)!=0 || r[4]!="NA" || r[5]!="NA")
                throw std::runtime_error("macro invalid unresolved projection");
        };
        consume(first,1);
        for(std::size_t i=2;i<reads.size();++i){
            if(!std::getline(in,line))throw std::runtime_error("macro missing query row");
            consume(split(line),i);
        }
        windows.push_back(std::move(w));ref_cursor=to;
        if(windows.size()>1000000)throw std::runtime_error("macro too many windows");
    }
    if(in.bad() || ref_cursor!=reads[0].length)throw std::runtime_error("macro incomplete window coverage");
    return windows;
}
inline bool any_candidate(const Window& w){
    for(const auto& r:w.reads)if(r.present)return true;
    return false;
}
inline bool continuous(const Window& earlier,const Window& later){
    if(earlier.to!=later.from || earlier.reads.size()!=later.reads.size())return false;
    if(any_candidate(earlier)!=any_candidate(later))return false;
    bool shared=false;
    for(std::size_t i=0;i<earlier.reads.size();++i){
        const auto& a=earlier.reads[i];const auto& b=later.reads[i];
        // Do not connect windows through different sets of supporting reads.
        if(a.present!=b.present)return false;
        if(!a.present)continue;
        shared=true;
        // Overlap <= 8kb is tolerated for *candidate estimates only*.
        // True residue coordinates are still guarded by the unchanged Stage.
        if(b.from<a.from || b.to<=a.to ||
           (a.to>b.from && a.to-b.from>8192))return false;
    }
    return shared || !any_candidate(earlier);
}
inline Plan make_plan(std::vector<Window> windows,Settings settings={}){
    validate_settings(settings);
    Plan out;out.windows=std::move(windows);
    if(out.windows.empty())return out;
    out.window_segment.assign(out.windows.size(),0);
    auto start=[&](std::size_t wi){
        const auto& w=out.windows[wi];
        Segment seg;seg.id=out.segments.size()+1;seg.from=w.from;seg.to=w.from;
        seg.first_window=w.id;seg.last_window=w.id;seg.candidate=any_candidate(w);
        seg.reads.resize(w.reads.size());seg.support_windows.assign(w.reads.size(),0);
        seg.anchor_counts.assign(w.reads.size(),0);
        out.segments.push_back(std::move(seg));
    };
    start(0);
    for(std::size_t i=0;i<out.windows.size();++i){
        const auto& w=out.windows[i];
        if(i){
            const auto& prev=out.windows[i-1];
            auto& current=out.segments.back();
            const Pos next_size=w.to-current.from;
            const Pos current_size=current.to-current.from;
            const bool broken=!continuous(prev,w);
            const bool full=next_size>settings.maximum;
            // Prefer boundaries near the requested target, but do not create
            // a tiny trailing fragment merely to hit the target exactly.
            const bool target_reached=current_size>=settings.target &&
               (out.windows.back().to-w.from>=settings.minimum);
            if(broken || full || target_reached){
                current.short_exception=(current.to-current.from<settings.minimum);
                start(i);
            }
        }
        auto& seg=out.segments.back();
        if(w.from<seg.from || (i && w.from!=seg.to))throw std::runtime_error("macro noncontiguous window sequence");
        seg.to=w.to;seg.last_window=w.id;
        out.window_segment[i]=seg.id;
        for(std::size_t r=0;r<w.reads.size();++r){
            const auto& c=w.reads[r];
            if(!c.present)continue;
            auto& dest=seg.reads[r];
            if(!dest.present){dest=c;}
            else {dest.to=c.to;dest.anchors+=c.anchors;}
            dest.present=true;
            ++seg.support_windows[r];seg.anchor_counts[r]+=c.anchors;
        }
    }
    // terminal segments and fragments at loss-of-support boundaries remain
    // explicitly marked, not falsely promoted to 100kb homology blocks.
    for(auto& m:out.segments){
        m.short_exception=(m.to-m.from<settings.minimum);
        if(m.to-m.from>settings.maximum)throw std::runtime_error("macro exceeds maximum");
    }
    return out;
}
inline Plan from_staged_plan(const std::filesystem::path& path,
                             const std::vector<Read>& reads,Settings s={}){
    return make_plan(read_staged_windows(path,reads),s);
}
inline void write(const Plan& p,const std::vector<Read>& reads,const std::filesystem::path& path){
    if(reads.size()<2 || reads.size()>8)throw std::invalid_argument("macro invalid read count");
    // Refuse overwrite. Sidecar may be read without modifying final FASTA.
    if(std::filesystem::exists(path))throw std::runtime_error("macro report destination exists");
    std::ofstream output(path,std::ios::binary|std::ios::trunc);
    if(!output)throw std::runtime_error("cannot open macro report");
    output<<"# 5D.4T preliminary homology hypotheses, not verified ancestral correspondence\n";
    output<<"macro\tref_from\tref_to\tref_bp\tfirst_window\tlast_window\tread_id\tquery_from_est\tquery_to_est\tsupported_windows\tanchors\tmacro_status\n";
    for(const auto& seg:p.segments){
        if(seg.reads.size()!=reads.size()-1)throw std::runtime_error("macro read count mismatch");
        const auto status=seg.short_exception?"SHORT_BOUNDARY_EXCEPTION":
              seg.candidate?"CANDIDATE_ONLY_NOT_VERIFIED":"UNRESOLVED_NO_CANDIDATE";
        output<<seg.id<<'\t'<<seg.from<<'\t'<<seg.to<<'\t'<<seg.to-seg.from
              <<'\t'<<seg.first_window<<'\t'<<seg.last_window<<'\t'<<reads[0].id
              <<'\t'<<seg.from<<'\t'<<seg.to<<"\t0\t0\tREFERENCE_ONLY\n";
        for(std::size_t r=0;r<seg.reads.size();++r){
            const auto& c=seg.reads[r];
            output<<seg.id<<'\t'<<seg.from<<'\t'<<seg.to<<'\t'<<seg.to-seg.from
              <<'\t'<<seg.first_window<<'\t'<<seg.last_window<<'\t'<<reads[r+1].id
              <<'\t';
            if(c.present)output<<c.from<<'\t'<<c.to;
            else output<<"NA\tNA";
            output<<'\t'<<seg.support_windows[r]<<'\t'<<seg.anchor_counts[r]<<'\t'
                  <<(c.present?status:"UNRESOLVED_NO_CANDIDATE")<<'\n';
        }
    }
    output.flush();if(!output)throw std::runtime_error("macro report write failed");
}
} // namespace ultralong::macrosegments
