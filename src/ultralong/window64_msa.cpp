#include <cstdlib>
#include "ultralong/window64_msa.hpp"
#include "ultralong/divergence_rescue.hpp"
#include "ultralong/sp_quality.hpp"
#include "ultralong/macrosegments.hpp"
#include "ultralong/virtual_macrocontexts.hpp"
#include "ultralong/macro_feedback.hpp"
#include "ultralong/macro_block_feedback.hpp"
#include "ultralong/stage3_local.hpp"
#include "ultralong/multiway_recruit.hpp"
#include "ultralong/high_identity_local.hpp"
#include "ultralong/coherent_repeat_rescue.hpp"
#include "ultralong/local_work_budget.hpp"
#include "ultralong/window64_plan.hpp"
#include "ultralong/sparse_fasta.hpp"
#include "align/homology_plan.hpp"
#include "align/native_msa.hpp"
#include "ultralong/rescue_geometry.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <iostream>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <unistd.h>

namespace fs=std::filesystem;
namespace ultralong {
namespace {
using Pos=std::uint64_t;
struct Projection { Pos from=0,to=0; bool candidate=false, rescued=false; };
struct Window { Pos from=0,to=0; std::vector<Projection> query; };
struct Block { Pos from=0,to=0; std::vector<Projection> query; };
std::vector<std::string> tabs(const std::string& s) {
    std::vector<std::string> f;std::size_t start=0;
    while(true){const auto end=s.find('\t',start);f.push_back(s.substr(start,end==std::string::npos?end:end-start));if(end==std::string::npos)break;start=end+1;}
    return f;
}
Pos number(const std::string& s) {
    if(s.empty() || s.size()>20 || (s.size()>1 && s[0]=='0')) throw std::runtime_error("invalid noncanonical TSV number");
    Pos n=0;
    for(char c:s){if(c<'0'||c>'9'||n>(UINT64_MAX-static_cast<unsigned>(c-'0'))/10)throw std::runtime_error("invalid/overflow TSV number");n=n*10+static_cast<unsigned>(c-'0');}
    return n;
}
class PlanReader {
public:
    PlanReader(const fs::path& path,const SparseFasta& fasta): in_(path,std::ios::binary),fasta_(fasta) {
        if(!in_)throw std::runtime_error("cannot read staged window plan");
        std::string line;
        if(!std::getline(in_,line) || line!="# PR3D.4D.2 candidate-only, NO_MSA, NO_ORACLE, NO_VERIFIED_HOMOLOGY" ||
           !std::getline(in_,line) || line!="window\tread_id\tref_start\tref_end\tquery_start_est\tquery_end_est\tanchors\tstatus")
            throw std::runtime_error("unexpected window plan schema");
    }
    bool next(Window& w) {
        if(cursor_==fasta_.reads()[0].bases){
            std::string line;if(std::getline(in_,line))throw std::runtime_error("extra window plan records");
            if(in_.bad())throw std::runtime_error("window plan read error");
            return false;
        }
        if(!std::getline(in_,line_))throw std::runtime_error("truncated window plan");
        const auto first=tabs(line_);
        if(first.size()!=8 || first[1]!=fasta_.reads()[1].id)throw std::runtime_error("bad plan row order");
        const Pos win_idx=++window_index_;
        if(number(first[0])!=win_idx)throw std::runtime_error("window index discontinuity");
        const Pos from=number(first[2]),to=number(first[3]);
        if(from!=cursor_ || from>=to || to>fasta_.reads()[0].bases || to-from>65536)
            throw std::runtime_error("invalid window boundaries");
        w=Window{from,to,std::vector<Projection>(fasta_.reads().size()-1)};
        parseRow(first,1,w);
        for(std::size_t r=2;r<fasta_.reads().size();++r){
            if(!std::getline(in_,line_))throw std::runtime_error("window plan missing query row");
            const auto f=tabs(line_);
            if(f.size()!=8 || f[1]!=fasta_.reads()[r].id || number(f[0])!=win_idx)
                throw std::runtime_error("window plan read id/order mismatch");
            parseRow(f,r,w);
        }
        cursor_=to;
        return true;
    }
private:
    void parseRow(const std::vector<std::string>& f,std::size_t r,Window& w) {
        if(number(f[2])!=w.from || number(f[3])!=w.to)throw std::runtime_error("window plan interval mismatch");
        auto& q=w.query.at(r-1);
        if(f[7]=="CANDIDATE_ONLY" || f[7]=="RESCUE_CANDIDATE_ONLY"){
            q.from=number(f[4]);q.to=number(f[5]);
            if(q.from>=q.to||q.to>fasta_.reads()[r].bases || number(f[6])<4)
                throw std::runtime_error("unsafe candidate geometry in window plan");
            q.candidate=true; q.rescued=(f[7]=="RESCUE_CANDIDATE_ONLY");
        }else if(f[7].rfind("UNRESOLVED_",0)==0){
            if(f[4]!="NA"||f[5]!="NA")throw std::runtime_error("unresolved plan must have NA bounds");
        }else throw std::runtime_error("unknown window planner status");
    }
    std::ifstream in_;const SparseFasta& fasta_;
    std::string line_;Pos cursor_=0,window_index_=0;
};

// Validate every read/range returned by the pre-existing local planner.
std::vector<Block> localBlocks(const homology_plan::Plan& p,const std::vector<homology_plan::Sequence>& reads) {
    if(p.boundaries.size()<2)throw std::runtime_error("local plan has no blocks");
    std::vector<Block> out(p.boundaries.size()-1);
    std::vector<std::vector<bool>> seen(out.size(),std::vector<bool>(reads.size()));
    std::istringstream input(homology_plan::asTsv(p));
    std::string line;
    bool header=false;
    while(std::getline(input,line)){
        if(line.empty()||line[0]=='#')continue;
        if(!header){if(line!="block\tread_id\tref_start\tref_end\tquery_start_est\tquery_end_est\tleft_anchor_distance\tright_anchor_distance\tsupported_seed_count\tstatus")
            throw std::runtime_error("unexpected local planner schema");header=true;continue;}
        const auto f=tabs(line);
        if(f.size()!=10)throw std::runtime_error("bad local planner row");
        const Pos b=number(f[0]);
        if(b<1||b>out.size())throw std::runtime_error("local planner block out of range");
        std::size_t r=reads.size();
        for(std::size_t j=0;j<reads.size();++j)if(f[1]==reads[j].id){r=j;break;}
        if(r==reads.size() || seen[b-1][r])throw std::runtime_error("local planner duplicate/unknown read");
        seen[b-1][r]=true;
        auto& block=out[b-1];
        if(block.query.empty())block.query.resize(reads.size()-1);
        const Pos start=number(f[2]),end=number(f[3]);
        if(start!=p.boundaries[b-1].reference || end!=p.boundaries[b].reference || end<=start)
            throw std::runtime_error("inconsistent local planner reference bounds");
        block.from=start;block.to=end;
        if(r==0){
            if(f[9]!="REFERENCE_ONLY" || number(f[4])!=start || number(f[5])!=end)
                throw std::runtime_error("bad local reference row");
        }else if(f[9]=="CANDIDATE_ONLY"){
            auto& q=block.query[r-1];
            q.from=number(f[4]);q.to=number(f[5]);
            if(q.from>=q.to || q.to>reads[r].bases.size() || number(f[8])<3)
                throw std::runtime_error("out-of-bounds local projection");
            q.candidate=true;
        }else if(f[9]!="UNRESOLVED")throw std::runtime_error("unknown local status");
    }
    if(!header)throw std::runtime_error("local planner header missing");
    for(const auto& row:seen)for(bool found:row)if(!found)throw std::runtime_error("truncated local planner TSV");
    return out;
}

class Stage {
public:
    Stage(const fs::path& output,const fs::path& report,const SparseFasta& fasta):out_(output),report_(report),fasta_(fasta),cursor_(fasta.reads().size()) {
        if(out_==report_ || out_==fasta.path()||report_==fasta.path()||out_.parent_path()!=report_.parent_path()||
           fs::exists(out_)||fs::exists(report_)||!fs::is_directory(out_.parent_path()))
            throw std::invalid_argument("input, output, report must be distinct new files in a shared directory");
        auto temp=out_.parent_path()/(".halign4_outofcore_XXXXXX");
        auto pattern=temp.string();std::vector<char> buffer(pattern.begin(),pattern.end());buffer.push_back('\0');
        if(!mkdtemp(buffer.data()))throw std::runtime_error("cannot allocate private MSA staging directory");
        dir_=buffer.data();
        for(std::size_t r=0;r<fasta_.reads().size();++r){
            auto file=std::make_unique<std::ofstream>(dir_/("read_"+std::to_string(r)+".raw"),std::ios::binary|std::ios::trunc);
            if(!*file)throw std::runtime_error("cannot open MSA row spool");
            spools_.push_back(std::move(file));
        }
        journal_.open(dir_/"blocks.tsv",std::ios::binary|std::ios::trunc);
        if(!journal_)throw std::runtime_error("cannot open report spool");
        journal_<<"status\twindow\tblock\tread_id\tquery_start\tquery_end\tref_start\tref_end\tcolumns\tnote\n";
    }
    ~Stage(){if(!dir_.empty()){std::error_code ec;fs::remove_all(dir_,ec);}}
    const fs::path& dir()const{return dir_;}
    Pos cursor(std::size_t r)const{return cursor_.at(r);}
    Pos columns()const{return width_;}
    Pos privateBases()const{return private_bases_;}
    void privateRegion(std::size_t r,Pos to,Pos window,Pos block,const char* reason) {
        if(r>=cursor_.size()||to<cursor_[r]||to>fasta_.reads()[r].bases)throw std::runtime_error("private region out of bounds");
        const Pos begin=cursor_[r];
        static constexpr Pos CHUNK=1<<16;
        Pos pos=begin;
        while(pos<to){
            const auto n=std::min(CHUNK,to-pos);
            auto bases=fasta_.slice(r,pos,n,CHUNK);
            for(std::size_t j=0;j<cursor_.size();++j){
                if(j==r)write(j,bases);else gaps(j,n);
            }
            width_+=n;private_bases_+=n;pos+=n;
        }
        if(to!=begin) journal_<<"PRIVATE\t"<<window<<'\t'<<block<<'\t'<<fasta_.reads()[r].id<<'\t'<<begin<<'\t'<<to
                              <<"\tNA\tNA\t"<<to-begin<<'\t'<<reason<<'\n';
        cursor_[r]=to;
    }
    void accepted(Pos window,Pos block,const std::vector<std::size_t>& chosen,
                  const std::vector<Pos>& begin,const std::vector<Pos>& end,
                  const native_msa::Alignment& msa,Pos ref_from,Pos ref_to,
                  const std::vector<bool>& rescued){
        if(chosen.empty()||chosen.size()!=msa.rows.size()||chosen.size()!=rescued.size()||msa.columns==0)throw std::runtime_error("invalid local MSA shape");
        for(std::size_t i=0;i<chosen.size();++i){
            const auto r=chosen[i];
            if(r>=cursor_.size()||begin[i]!=cursor_[r]||end[i]<begin[i]||end[i]>fasta_.reads()[r].bases||
               msa.rows[i].id!=fasta_.reads()[r].id || msa.rows[i].bases.size()!=msa.columns)
                throw std::runtime_error("local MSA row ordering/cursor/width violation");
            std::string observed;
            for(char c:msa.rows[i].bases){
                if(c!='-'){
                    if(c!='A'&&c!='C'&&c!='G'&&c!='T'&&c!='N')throw std::runtime_error("local MSA returned unexpected base");
                    observed.push_back(c);
                }
            }
            if(observed!=fasta_.slice(r,begin[i],end[i]-begin[i],100000))
                throw std::runtime_error("local MSA DNA reconstruction failed");
        }
        for(std::size_t r=0;r<cursor_.size();++r){
            const auto it=std::find(chosen.begin(),chosen.end(),r);
            if(it==chosen.end())gaps(r,msa.columns);
            else write(r,msa.rows[static_cast<std::size_t>(it-chosen.begin())].bases);
        }
        for(std::size_t i=0;i<chosen.size();++i){
            const auto r=chosen[i];cursor_[r]=end[i];
            journal_<<"ANCHORED_LOCAL_ABPOA\t"<<window<<'\t'<<block<<'\t'<<fasta_.reads()[r].id<<'\t'
                    <<begin[i]<<'\t'<<end[i]<<'\t'<<ref_from<<'\t'<<ref_to<<'\t'<<msa.columns
                    <<(rescued[i] ? "\tRESCUE_K9_10_HEURISTIC_NOT_VERIFIED\n" :
                                      "\tHEURISTIC_NOT_VERIFIED\n");
        }
        width_+=msa.columns;
    }
    void publish() {
        for(std::size_t r=0;r<cursor_.size();++r)
            if(cursor_[r]!=fasta_.reads()[r].bases)throw std::runtime_error("not all original DNA was consumed");
        for(auto& o:spools_){o->flush();o->close();if(!*o)throw std::runtime_error("spool finalization failed");}
        journal_.flush();journal_.close();if(!journal_)throw std::runtime_error("report finalization failed");
        std::ofstream out(dir_/"final.fasta",std::ios::binary|std::ios::trunc);
        if(!out)throw std::runtime_error("cannot write staged aligned FASTA");
        static constexpr std::size_t SZ=1<<16;
        std::array<char,SZ> buf{};
        for(std::size_t r=0;r<cursor_.size();++r){
            const auto path=dir_/("read_"+std::to_string(r)+".raw");
            if(fs::file_size(path)!=width_)throw std::runtime_error("MSA row spool width mismatch");
            std::ifstream in(path,std::ios::binary);
            if(!in)throw std::runtime_error("cannot reopen MSA spool");
            out<<'>'<<fasta_.reads()[r].id<<'\n';
            Pos cursor=0, ref_start=0, ref_end=0;
            std::string ref_buffer;
            Pos col=0;
            while(in){
                in.read(buf.data(),static_cast<std::streamsize>(buf.size()));const auto count=in.gcount();
                for(std::streamsize i=0;i<count;++i){
                    const auto c=buf[static_cast<std::size_t>(i)];
                    if(c!='-'){
                        if(cursor>=ref_end){
                            if(cursor>=fasta_.reads()[r].bases)throw std::runtime_error("MSA has extra bases");
                            ref_start=cursor;ref_end=cursor+std::min<Pos>(SZ,fasta_.reads()[r].bases-cursor);
                            ref_buffer=fasta_.slice(r,ref_start,ref_end-ref_start,SZ);
                        }
                        if(c!=ref_buffer[static_cast<std::size_t>(cursor-ref_start)])
                            throw std::runtime_error("final streamed FASTA mismatches input DNA");
                        ++cursor;
                    }
                    out.put(c);++col;if(col%80==0)out.put('\n');
                }
            }
            if(in.bad()||col!=width_||cursor!=fasta_.reads()[r].bases)
                throw std::runtime_error("final FASTA not rectangular/lossless");
            if(col%80!=0)out.put('\n');
        }
        out.flush();out.close();if(!out)throw std::runtime_error("final FASTA write failed");
        fs::create_hard_link(dir_/"final.fasta",out_);
        try{fs::create_hard_link(dir_/"blocks.tsv",report_);}catch(...){std::error_code ec;fs::remove(out_,ec);throw;}
    }
    std::ofstream& report(){return journal_;}
private:
    void write(std::size_t r,const std::string& text) {
        spools_[r]->write(text.data(),static_cast<std::streamsize>(text.size()));
        if(!*spools_[r])throw std::runtime_error("MSA spool write error");
    }
    void gaps(std::size_t r,Pos n) {
        static const std::string chars(1<<16,'-');
        while(n){
            const auto take=static_cast<std::size_t>(std::min<Pos>(n,chars.size()));
            spools_[r]->write(chars.data(),static_cast<std::streamsize>(take));
            if(!*spools_[r])throw std::runtime_error("gap spool write failed");
            n-=take;
        }
    }
    fs::path dir_,out_,report_;
    const SparseFasta& fasta_;
    std::vector<Pos> cursor_;
    std::vector<std::unique_ptr<std::ofstream>> spools_;
    std::ofstream journal_;
    Pos width_=0,private_bases_=0;
};

bool plausible(const native_msa::Alignment& a,const std::vector<native_msa::Sequence>& local,double minimum){
    if(a.rows.size()!=local.size()||a.columns==0||a.columns>100000)return false;
    for(std::size_t r=0;r<local.size();++r){
        if(a.rows[r].id!=local[r].id||a.rows[r].bases.size()!=a.columns)return false;
    }
    for(std::size_t r=1;r<local.size();++r){
        std::size_t paired=0,match=0;
        for(std::size_t c=0;c<a.columns;++c){
            const auto ref=a.rows[0].bases[c],q=a.rows[r].bases[c];
            if(ref!='-'&&q!='-'){
                ++paired;if(ref==q&&ref!='N')++match;
            }
        }
        const auto minlen=std::min(local[0].bases.size(),local[r].bases.size());
        if(paired*100<minlen*65 || paired==0||static_cast<double>(match)/paired<minimum)return false;
    }
    return true;
}
} // anonymous namespace

WindowMsaStats runWindowMsa(const fs::path& in,const fs::path& output,const fs::path& report,WindowMsaConfig cfg) {
    if (cfg.max_rescue_work_cells!=0 && !cfg.rescue_unresolved)
        throw std::invalid_argument("work cells budget requires rescue mode");
    // PR3D.4D.5D.2F: a strict, bounded set of opt-in block targets.
    // The original 5D2E single-target syntax remains unchanged.
    const char* publish_env=std::getenv("HALIGN4_5D2E_PUBLISH");
    const bool publish_requested=publish_env && std::string(publish_env)=="1";
    const char* publish_target_env=std::getenv("HALIGN4_5D2E_TARGET");
    const std::string publish_target=publish_target_env ? publish_target_env : "";
    const char* multiple_env=std::getenv("HALIGN4_5D2F_TARGETS");
    const bool multiple_requested=multiple_env!=nullptr;
    // PR3D.4D.5D.2G: explicit opt-in, bounded automatic block selection.
    // The default, 5D2E single target and 5D2F target-list modes are unchanged.
    const char* auto_env=std::getenv("HALIGN4_5D2G_AUTO");
    if(auto_env && std::string(auto_env)!="1")
        throw std::invalid_argument("5D2G AUTO accepts only 1 when set");
    const bool auto_requested=auto_env!=nullptr;
    if(auto_requested && (!publish_requested || publish_target_env || multiple_requested))
        throw std::invalid_argument("5D2G AUTO requires PUBLISH=1 and forbids explicit targets");
    // PR3D.4D.5D.2H: opt-in attempt budget, bounded to avoid runaway work.
    // Default remains eight. Override is only legal with 5D2G auto enabled.
    std::size_t auto_max_attempts=8;
    const char* attempts_env=std::getenv("HALIGN4_5D2H_MAX_ATTEMPTS");
    // PR3D.4D.5D.2N: separate explicit experiment, keeping 5D.2M's
    // default 8 and normal maximum 32 unchanged. All per-call work-cell,
    // geometry, structural and transactional publication gates still apply.
    const char* extended_env=std::getenv("HALIGN4_5D2N_EXTENDED_ATTEMPTS");
    if(extended_env){
        if(std::string(extended_env)!="1")
            throw std::invalid_argument("5D2N EXTENDED_ATTEMPTS accepts only 1 when set");
        if(!auto_requested || !publish_requested || !cfg.rescue_unresolved ||
           cfg.max_rescue_work_cells==0 || !attempts_env)
            throw std::invalid_argument("5D2N EXTENDED_ATTEMPTS requires AUTO=1, PUBLISH=1, rescue, nonzero work cap and MAX_ATTEMPTS");
    }
    if(attempts_env){
        if(!auto_requested)
            throw std::invalid_argument("5D2H MAX_ATTEMPTS requires AUTO=1");
        const auto value=number(attempts_env);
        const auto max_allowed=extended_env ? std::uint64_t{96} : std::uint64_t{32};
        if(value<1 || value>max_allowed)
            throw std::invalid_argument(extended_env
                ? "5D2N MAX_ATTEMPTS must be 1..96"
                : "5D2H MAX_ATTEMPTS must be 1..32");
        auto_max_attempts=static_cast<std::size_t>(value);
    }
    std::size_t auto_eligible=0,auto_attempted=0,auto_skipped_limit=0;
    std::size_t auto_no_geometry=0,auto_no_budget_cut=0;
    std::set<std::string> publish_targets,seen_targets,committed_targets;
    if(publish_requested){
        if(cfg.max_rescue_work_cells==0 || !cfg.rescue_unresolved)
            throw std::invalid_argument("5D2E publication requires rescue and nonzero work cap");
        const auto canonical_target=[](const std::string& token) -> std::string {
            const auto sep=token.find(':');
            if(sep==std::string::npos || token.find(':',sep+1)!=std::string::npos)
                throw std::invalid_argument("5D2F target must be WINDOW:BLOCK");
            const auto window=number(token.substr(0,sep));
            const auto block=number(token.substr(sep+1));
            if(window==0 || block==0)
                throw std::invalid_argument("5D2F window/block must be positive");
            return std::to_string(window)+":"+std::to_string(block);
        };
        if(auto_requested) {
            // Do not preselect any blocks: 5D2G selects at runtime from
            // estimated over-budget work and rescued rows, never truth labels.
        } else if(multiple_requested){
            if(!publish_target.empty())
                throw std::invalid_argument("5D2F target list and 5D2E single target are exclusive");
            const std::string csv(multiple_env);
            if(csv.empty())throw std::invalid_argument("5D2F target list must not be empty");
            std::size_t start=0;
            while(true){
                const auto end=csv.find(',',start);
                const auto token=csv.substr(start,end==std::string::npos?end:end-start);
                const auto canonical=canonical_target(token);
                if(!publish_targets.insert(canonical).second)
                    throw std::invalid_argument("5D2F duplicate target: "+canonical);
                if(publish_targets.size()>8)
                    throw std::invalid_argument("5D2F target list exceeds eight blocks");
                if(end==std::string::npos)break;
                start=end+1;
            }
        } else {
            publish_targets.insert(canonical_target(publish_target));
        }
        const char* old_shadow=std::getenv("HALIGN4_5D2D_SHADOW");
        if(old_shadow && std::string(old_shadow)=="1")
            throw std::invalid_argument("5D2E publication and 5D2D shadow are mutually exclusive");
    }

    // PR3D.4D.5D.2J: opt-in native triple-shadow execution, with no Stage writes.
    const char* triple_shadow_env=std::getenv("HALIGN4_5D2J_SHADOW");
    const char* triple_shadow_target_env=std::getenv("HALIGN4_5D2J_TARGET");
    if(triple_shadow_env && std::string(triple_shadow_env)!="1")
        throw std::invalid_argument("5D2J SHADOW accepts only 1 when set");
    const bool triple_shadow_requested=triple_shadow_env!=nullptr;
    if(!triple_shadow_requested && triple_shadow_target_env)
        throw std::invalid_argument("5D2J TARGET requires SHADOW=1");
    std::string triple_shadow_target;
    if(triple_shadow_requested){
        if(publish_requested || cfg.max_rescue_work_cells==0 || !cfg.rescue_unresolved ||
           !triple_shadow_target_env ||
           (std::getenv("HALIGN4_5D2D_SHADOW") &&
             std::string(std::getenv("HALIGN4_5D2D_SHADOW"))=="1"))
            throw std::invalid_argument("5D2J shadow requires rescue and work cap, one target, and no publication/2D shadow");
        const std::string raw=triple_shadow_target_env;
        const auto colon=raw.find(':');
        if(colon==std::string::npos || raw.find(':',colon+1)!=std::string::npos)
            throw std::invalid_argument("5D2J TARGET must be WINDOW:BLOCK");
        const auto window=number(raw.substr(0,colon));
        const auto block=number(raw.substr(colon+1));
        if(window==0 || block==0)
            throw std::invalid_argument("5D2J TARGET coordinates must be positive");
        triple_shadow_target=std::to_string(window)+":"+std::to_string(block);
    }
    // PR3D.4D.5D.2K: targeted, opt-in triple publication during auto rescue.
    // The ordinary 5C, 5D2H and 5D2J shadow modes remain unchanged.
    const char* triple_publish_env=std::getenv("HALIGN4_5D2K_PUBLISH");
    const char* triple_publish_target_env=std::getenv("HALIGN4_5D2K_TARGET");
    if(triple_publish_env && std::string(triple_publish_env)!="1")
        throw std::invalid_argument("5D2K PUBLISH accepts only 1 when set");
    const bool triple_publish_requested=triple_publish_env!=nullptr;
    if(!triple_publish_requested && triple_publish_target_env)
        throw std::invalid_argument("5D2K TARGET requires PUBLISH=1");
    std::string triple_publish_target;
    bool triple_target_seen=false,triple_target_committed=false;
    if(triple_publish_requested){
        if(!auto_requested || !publish_requested || triple_shadow_requested ||
           cfg.max_rescue_work_cells==0 || !cfg.rescue_unresolved ||
           !triple_publish_target_env ||
           (std::getenv("HALIGN4_5D2D_SHADOW") &&
            std::string(std::getenv("HALIGN4_5D2D_SHADOW"))=="1"))
            throw std::invalid_argument("5D2K publication requires AUTO+PUBLISH, rescue, work cap, target and no shadow");
        const std::string raw=triple_publish_target_env;
        const auto colon=raw.find(':');
        if(colon==std::string::npos || raw.find(':',colon+1)!=std::string::npos)
            throw std::invalid_argument("5D2K TARGET must be WINDOW:BLOCK");
        const auto window=number(raw.substr(0,colon));
        const auto block=number(raw.substr(colon+1));
        if(window==0 || block==0)
            throw std::invalid_argument("5D2K TARGET coordinates must be positive");
        triple_publish_target=std::to_string(window)+":"+std::to_string(block);
    }
    // PR3D.4D.5D.2L: automatic three-way rescue only when the bounded
    // two-way planner cannot produce a budget-feasible cut. Strictly opt-in.
    const char* auto_triple_env=std::getenv("HALIGN4_5D2L_AUTO_TRIPLE");
    if(auto_triple_env && std::string(auto_triple_env)!="1")
        throw std::invalid_argument("5D2L AUTO_TRIPLE accepts only 1 when set");
    const bool auto_triple_requested=auto_triple_env!=nullptr;
    if(auto_triple_requested && (!auto_requested || !publish_requested ||
       triple_publish_requested || triple_shadow_requested ||
       cfg.max_rescue_work_cells==0 || !cfg.rescue_unresolved))
        throw std::invalid_argument("5D2L AUTO_TRIPLE requires AUTO+PUBLISH and rescue work cap; no targeted triple or shadow");
    std::size_t triple_auto_eligible=0,triple_auto_feasible=0;
    std::size_t triple_auto_attempted=0,triple_auto_committed=0;
    std::size_t triple_auto_no_cut=0,triple_auto_skipped_limit=0;
    // PR3D.4D.5D.2M: opt-in subdivision of over-budget PRIMARY-ONLY blocks.
    // Only three-or-more-row blocks are enabled in this first experiment.
    // Default and rescued-row automatic selection remain unchanged.
    const char* primary_env=std::getenv("HALIGN4_5D2M_AUTO_PRIMARY");
    if(primary_env && std::string(primary_env)!="1")
        throw std::invalid_argument("5D2M AUTO_PRIMARY accepts only 1 when set");
    const bool primary_auto_requested=primary_env!=nullptr;
    if(primary_auto_requested && (!auto_requested || !publish_requested ||
       triple_shadow_requested || triple_publish_requested ||
       cfg.max_rescue_work_cells==0 || !cfg.rescue_unresolved))
        throw std::invalid_argument("5D2M AUTO_PRIMARY requires AUTO+PUBLISH and rescue work cap; no targeted triple/shadow");
    std::size_t primary_eligible=0,primary_feasible=0;
    std::size_t primary_attempted=0,primary_committed=0;
    std::size_t primary_blocked=0,primary_skipped_limit=0;
    if(cfg.max_reads<2 || cfg.max_reads>8 || cfg.max_total_bases<2 || cfg.max_total_bases>800000000ULL ||
       cfg.local_max_bases<1000 || cfg.local_max_bases>12000 ||
       cfg.local_max_total_bases<cfg.local_max_bases ||cfg.local_max_total_bases>100000 ||
       !(cfg.min_reference_identity>=0.5 && cfg.min_reference_identity<=1))
        throw std::invalid_argument("invalid 3D4D3 bounded MSA config");
    // HALIGN4_5D4E_DIVERGENCE_RESCUE: opt-in, proposal-only rescue.
    const char* d4e_raw=std::getenv("HALIGN4_5D4E_DIVERGENCE_RESCUE");
    if(d4e_raw && std::string(d4e_raw)!="1")
        throw std::invalid_argument("5D4E divergence rescue accepts only 1 when set");
    const bool d4e_enabled=d4e_raw!=nullptr;
    // HALIGN4_5D4R_FLAG: requires divergence rescue PLUS a second explicit opt-in.
    const char* d4r_raw=std::getenv("HALIGN4_5D4R_LOCAL_ENABLE");
    if(d4r_raw && std::string(d4r_raw)!="1")
        throw std::invalid_argument("5D4R LOCAL_ENABLE accepts only 1");
    if(d4r_raw && !d4e_enabled)
        throw std::invalid_argument("5D4R requires --ultralong-divergence-rescue");
    const bool d4r_enabled=d4r_raw!=nullptr;
    // HALIGN4_5D4Q_LOCAL_AUDIT: opt-in diagnostics only, no change in decisions.
    const char* d4q_env=std::getenv("HALIGN4_5D4Q_LOCAL_AUDIT");
    const bool d4q_enabled=d4q_env && std::string(d4q_env)=="1";
    if(d4e_enabled && !cfg.rescue_unresolved)
        throw std::invalid_argument("5D4E divergence rescue requires --ultralong-stream-rescue");
    const auto source=fs::absolute(in).lexically_normal();
    // HALIGN4_5D4S_SP_REPORT: opt-in read-only final-MSA quality score.
    const char* sp_env=std::getenv("HALIGN4_SP_REPORT");
    if(sp_env && std::string(sp_env)!="1")
        throw std::invalid_argument("HALIGN4_SP_REPORT accepts only 1");
    const bool sp_enabled=sp_env!=nullptr;
    // HALIGN4_5D4T_MACROSEGMENTS: opt-in candidate macroplan, MSA unchanged.
    const char* macro_raw=std::getenv("HALIGN4_MACROSEGMENTS");
    if(macro_raw && std::string(macro_raw)!="1")
        throw std::invalid_argument("HALIGN4_MACROSEGMENTS accepts only 1");
    const bool macro_enabled=(macro_raw!=nullptr);
    // HALIGN4_5D4U_VIRTUAL_MACROCONTEXTS: opt-in virtual/overlapping planning.
    const char* vm_raw=std::getenv("HALIGN4_VIRTUAL_MACROS");
    if(vm_raw && std::string(vm_raw)!="1")
        throw std::invalid_argument("HALIGN4_VIRTUAL_MACROS accepts only 1");
    const bool vm_enabled=vm_raw!=nullptr;
    // HALIGN4_5D4V_CONTEXT_FEEDBACK: separate opt-in from divergence rescue.
    const char* vf_raw=std::getenv("HALIGN4_MACRO_FEEDBACK");
    if(vf_raw && std::string(vf_raw)!="1")
        throw std::invalid_argument("HALIGN4_MACRO_FEEDBACK accepts only 1");
    const bool vf_enabled=vf_raw!=nullptr;
    if(vf_enabled && (!vm_enabled || !cfg.rescue_unresolved))
        throw std::invalid_argument("5D4V needs HALIGN4_VIRTUAL_MACROS=1 and stream rescue");
    std::size_t vf_proposed=0,vf_rejected=0,vf_no_prior=0;
    // HALIGN4_STAGE2_BLOCK_MACRO_FEEDBACK: independent opt-in block-level
    // recruitment; no modification to --ultralong-divergence-rescue.
    const char* mb_raw=std::getenv("HALIGN4_MACRO_BLOCK_FEEDBACK");
    if(mb_raw && std::string(mb_raw)!="1")
        throw std::invalid_argument("HALIGN4_MACRO_BLOCK_FEEDBACK accepts only 1");
    const bool mb_enabled=mb_raw!=nullptr;
    if(mb_enabled && !vm_enabled)
        throw std::invalid_argument("macro block feedback requires HALIGN4_VIRTUAL_MACROS=1");
    std::size_t mb_checked=0,mb_no_support=0,mb_rejected=0;
    std::size_t mb_proposed=0,mb_accepted=0;
    // HALIGN4_STAGE3_LOCAL_CONSOLIDATION: new, independent opt-in.
    const char* s3_raw=std::getenv("HALIGN4_LOCAL_CONSOLIDATE");
    if(s3_raw && std::string(s3_raw)!="1")
        throw std::invalid_argument("HALIGN4_LOCAL_CONSOLIDATE accepts only 1");
    const bool s3_enabled=s3_raw!=nullptr;
    if(s3_enabled && (!mb_enabled || !vm_enabled))
        throw std::invalid_argument("stage3 requires MACRO_BLOCK_FEEDBACK and VIRTUAL_MACROS");
    std::size_t s3_logical_parts=0,s3_splits=0,s3_direct=0,s3_postcheck_saved=0;
    // HALIGN4_STAGE4B_MULTIWAY_RECRUIT: opt-in only, does not change divergence.
    const char* mw_raw=std::getenv("HALIGN4_MULTIWAY_LOCAL_RECRUIT");
    if(mw_raw && std::string(mw_raw)!="1")
        throw std::invalid_argument("HALIGN4_MULTIWAY_LOCAL_RECRUIT accepts only 1");
    const bool mw_enabled=mw_raw!=nullptr;
    if(mw_enabled && (!s3_enabled || !mb_enabled || !vm_enabled))
        throw std::invalid_argument("multiway recruitment requires stage3 and macrocontexts");
    std::size_t mw_checked=0,mw_proposed=0,mw_accepted=0,mw_rejected=0;
    std::size_t mw_virtual_splits=0,mw_short_parts=0;
    std::size_t mw_replaced_unsuitable=0;
    if(vm_enabled && !macro_enabled)
        throw std::invalid_argument("virtual macros require HALIGN4_MACROSEGMENTS=1");
    const auto out=fs::absolute(output).lexically_normal();
    auto macro_destination=out;
    macro_destination += ".macro.tsv";
    if(macro_enabled && fs::exists(macro_destination))
        throw std::invalid_argument("macro segment sidecar already exists");
    auto vm_destination=out;
    vm_destination += ".virtual-macros.tsv";
    if(vm_enabled && fs::exists(vm_destination))
        throw std::invalid_argument("virtual macro sidecar already exists");
    fs::path sp_destination=out;
    sp_destination += ".sp.json";
    if(sp_enabled && fs::exists(sp_destination))
        throw std::invalid_argument("SP sidecar already exists; refusing overwrite");
    const auto side=fs::absolute(report).lexically_normal();
    if(source==out||source==side||out==side||!fs::is_directory(out.parent_path())||
       out.parent_path()!=side.parent_path()||fs::exists(out)||fs::exists(side))
        throw std::invalid_argument("MSA output/report must be distinct new paths in shared parent");
    const auto fasta=SparseFasta::build(source,65536,cfg.max_reads);
    if(fasta.reads().size()<2||fasta.totalBases()>cfg.max_total_bases)
        throw std::invalid_argument("source exceeds DNA/reads bounded budget");
    Stage stage(out,side,fasta);
    Window64Config wc;
    wc.max_reads=cfg.max_reads;wc.max_total_bases=cfg.max_total_bases;
    wc.rescue_unresolved=cfg.rescue_unresolved;
    const auto pstats=planWindows(source,stage.dir()/"window_plan.tsv",wc);
    std::optional<macrosegments::Plan> macro_plan;
    std::optional<virtual_macrocontexts::Planner> virtual_macro_plan;
    std::vector<macrosegments::Read> macro_reads;
    if(macro_enabled){
        macro_reads.reserve(fasta.reads().size());
        for(const auto& r:fasta.reads())macro_reads.push_back({r.id,r.bases});
        macro_plan=macrosegments::from_staged_plan(
            stage.dir()/"window_plan.tsv",macro_reads);
        if(vm_enabled){
            virtual_macrocontexts::Settings settings;
            settings.minimum=100000;
            settings.preferred=100000;
            settings.maximum=1000000;
            virtual_macro_plan.emplace(*macro_plan,macro_reads,settings);
            std::cerr<<"HALIGN4_VIRTUAL_MACROS"
                     <<"\tmode=DYNAMIC_OVERLAPPING_CONTEXTS"
                     <<"\tpreferred_bp="<<settings.preferred
                     <<"\tmax_bp="<<settings.maximum
                     <<"\tstatus=READ_ONLY_SCHEDULER"<<'\n';
        }
        std::cerr<<"HALIGN4_MACROSEGMENTS"
                 <<"\tsegments="<<macro_plan->segments.size()
                 <<"\twindows="<<macro_plan->windows.size()
                 <<"\tstatus=PRELIMINARY_CANDIDATE_PLAN"<<'\n';
    }
    PlanReader plans(stage.dir()/"window_plan.tsv",fasta);
    WindowMsaStats stats;
    stats.original_bases=fasta.totalBases();stats.windows=pstats.windows;
    stats.candidate_query_windows=pstats.candidate_pairs;
    stats.rescued_window_candidates=pstats.rescued_candidate_pairs;
    homology_plan::Config pc;
    pc.target_block_bases=5000;pc.boundary_radius=1000;
    pc.strict_candidate_guard=true;pc.recover_indel_flanks=true;
    // 5D.4D: opt-in, read-only recruitment diagnostic. No oracle access.
    const char* d4d_flag=std::getenv("HALIGN4_5D4D_RECRUIT_TRACE");
    const bool d4d_enabled=d4d_flag && std::string(d4d_flag)=="1";
    const char* d4d_filter_raw=std::getenv("HALIGN4_5D4D_TRACE_READ");
    const std::string d4d_filter=d4d_filter_raw ? d4d_filter_raw : "";
    const auto d4d_row=[&](const std::string& id){
        return d4d_enabled && (d4d_filter.empty() || d4d_filter==id);
    };
    Window w;Pos win_idx=0;
    while(plans.next(w)){
        ++win_idx;
        if(virtual_macro_plan){
            const auto& view=virtual_macro_plan->enter_window(
                static_cast<std::size_t>(win_idx-1));
            if(view.ref_from>w.from || view.ref_to<w.to)
                throw std::runtime_error("virtual macro does not cover active window");
        }
        if(macro_plan){
            if(win_idx>macro_plan->windows.size() ||
               macro_plan->windows[win_idx-1].from!=w.from ||
               macro_plan->windows[win_idx-1].to!=w.to)
                throw std::runtime_error("macro/window planner desynchronized");
            const auto macro_id=macro_plan->window_segment[win_idx-1];
            if(win_idx==1 || macro_id!=macro_plan->window_segment[win_idx-2])
                std::cerr<<"HALIGN4_MACROSEGMENTS"
                         <<"\tmacro="<<macro_id
                         <<"\tref_from="<<w.from
                         <<"\tstatus=WINDOW_GROUP_START"<<'\n';
        }
        // 5D.4E: only revisit entries rejected by the existing window planner.
        // Search is restricted around a collinear *hypothesis* based on relative
        // read lengths. Multiple independent probes must support it. Neither
        // the oracle nor local truth labels are available to this method.
        if(d4e_enabled){
            const auto ref_window=fasta.slice(0,w.from,w.to-w.from,65536);
            const auto ref_total=fasta.reads()[0].bases;
            for(std::size_t r=1;r<fasta.reads().size();++r){
                auto& q=w.query[r-1];
                if(q.candidate)continue;
                const auto query_total=fasta.reads()[r].bases;
                const auto p0=divergence_rescue::expected(w.from,ref_total,query_total);
                const auto p1=divergence_rescue::expected(w.to,ref_total,query_total);
                constexpr Pos flank=8192;
                const auto from=p0>flank?p0-flank:Pos(0);
                const auto to=p1>=query_total || query_total-p1<flank?query_total:p1+flank;
                if(to<=from || to-from>100000){
                    std::cerr<<"HALIGN4_5D4E\tread="<<fasta.reads()[r].id
                             <<"\twindow="<<win_idx<<"\tstate=UNSAFE_SEARCH_SPAN\n";
                    continue;
                }
                const auto query_region=fasta.slice(r,from,to-from,100000);
                auto candidate=divergence_rescue::seek(
                    ref_window,query_region,from,w.from,ref_total,query_total,
                    stage.cursor(r));
                // HALIGN4_5D4P_REPEAT_CHAIN: fallback only in opt-in divergence
                // mode, when the older 5D.4E seek produced no proposal.
                // Proposals remain subject to the native local homology planner.
                if(!candidate){
                    candidate=coherent_repeat_rescue::seek(
                        ref_window,query_region,from,w.from,ref_total,query_total,
                        stage.cursor(r));
                    std::cerr<<"HALIGN4_5D4P\tread="<<fasta.reads()[r].id
                             <<"\twindow="<<win_idx
                             <<"\tstate="<<(candidate ? "COHERENT_REPEAT_PROPOSED_ONLY" : "NO_REPEAT_PROPOSAL")
                             <<"\n";
                }
                if(candidate){
                    q.from=candidate->from;q.to=candidate->to;
                    q.candidate=true;q.rescued=true;
                    std::cerr<<"HALIGN4_5D4E\tread="<<fasta.reads()[r].id
                             <<"\twindow="<<win_idx
                             <<"\tstate=PROPOSED_ONLY"
                             <<"\tquery_from="<<q.from<<"\tquery_to="<<q.to
                             <<"\twitnesses="<<candidate->witnesses
                             <<"\tmin_identity_milli="<<candidate->best_min_identity_milli<<"\n";
                }else{
                    std::cerr<<"HALIGN4_5D4E\tread="<<fasta.reads()[r].id
                             <<"\twindow="<<win_idx
                             <<"\tstate=NO_SAFE_PROPOSAL\n";
                }
            }
        }
        // 5D.4V: use *accepted* history within the virtual context as a
        // hypothesis for a missing window. No proportional-coordinate guess,
        // no changes to divergence rescue, no >12kb local MSA.
        if(vf_enabled){
            const auto wi=static_cast<std::size_t>(win_idx-1);
            const auto& view=virtual_macro_plan->online_views().at(wi);
            for(std::size_t r=1;r<fasta.reads().size();++r){
                auto& q=w.query[r-1];
                if(q.candidate)continue;
                const auto predicted=macro_feedback::propose_from_accepted(
                    *virtual_macro_plan,wi,r,w.from,w.to,stage.cursor(r),fasta.reads()[r].bases);
                if(!predicted){++vf_no_prior;continue;}
                const auto qctx_begin_signed=static_cast<std::int64_t>(view.ref_from)+predicted->delta;
                const auto qctx_end_signed=static_cast<std::int64_t>(view.ref_to)+predicted->delta;
                if(qctx_begin_signed<0 || qctx_end_signed<=qctx_begin_signed ||
                   static_cast<std::uint64_t>(qctx_end_signed)>fasta.reads()[r].bases){
                    ++vf_rejected;continue;
                }
                const auto qctx_begin=static_cast<Pos>(qctx_begin_signed);
                const auto qctx_end=static_cast<Pos>(qctx_end_signed);
                const auto ref_context=fasta.slice(0,view.ref_from,
                    view.ref_to-view.ref_from,1000000);
                const auto query_context=fasta.slice(r,qctx_begin,
                    qctx_end-qctx_begin,1000000);
                const auto evidence=macro_feedback::validate(ref_context,query_context,
                    view.ref_from,qctx_begin,w.from,w.to,predicted->from);
                if(!evidence.safe){++vf_rejected;continue;}
                q.from=predicted->from;q.to=predicted->to;
                q.candidate=true;q.rescued=true;
                ++vf_proposed;
                std::cerr<<"HALIGN4_MACRO_FEEDBACK"
                         <<"\twindow="<<win_idx<<"\tread="<<fasta.reads()[r].id
                         <<"\tref_from="<<w.from<<"\tref_to="<<w.to
                         <<"\tquery_from="<<q.from<<"\tquery_to="<<q.to
                         <<"\tprior_blocks="<<predicted->supporting_blocks
                         <<"\tunique_witnesses="<<evidence.unique_witnesses
                         <<"\tmismatches="<<evidence.mismatches
                         <<"\tdecision=CONTEXT_GUIDED_CANDIDATE_NOT_TRUTH"<<'\n';
            }
        }
        for(std::size_t r=1;r<fasta.reads().size();++r){
            const auto& q=w.query[r-1];
            const auto& id=fasta.reads()[r].id;
            if(!d4d_row(id))continue;
            const char* state= !q.candidate ? "WINDOW_NO_CANDIDATE" :
                q.from<stage.cursor(r) ? "WINDOW_CURSOR_CONFLICT" :
                q.to<q.from || q.to-q.from>100000 ? "WINDOW_SPAN_EXCEEDED" : "WINDOW_ELIGIBLE";
            std::cerr<<"HALIGN4_5D4D\tphase=WINDOW"
                     <<"\tread="<<id<<"\twindow="<<win_idx
                     <<"\tref_from="<<w.from<<"\tref_to="<<w.to
                     <<"\tq_from="<<q.from<<"\tq_to="<<q.to
                     <<"\tstate="<<state<<"\n";
        }
        // Each window candidate interval is sliced ONCE and expressed locally.
        // The local homology planner introduces smaller evidence-based partitions.
        std::vector<homology_plan::Sequence> local;
        std::vector<std::size_t> index;
        std::vector<Pos> global_begin;
        local.push_back({fasta.reads()[0].id,fasta.slice(0,w.from,w.to-w.from,65536)});
        index.push_back(0);global_begin.push_back(w.from);
        for(std::size_t r=1;r<fasta.reads().size();++r){
            const auto q=w.query[r-1];
            if(!q.candidate || q.from<stage.cursor(r))continue;
            if(q.to-q.from>100000)continue;
            local.push_back({fasta.reads()[r].id,fasta.slice(r,q.from,q.to-q.from,100000)});
            index.push_back(r);global_begin.push_back(q.from);
        }
        if(local.size()<2){stage.privateRegion(0,w.to,win_idx,0,"WINDOW_NOT_SUPPORTED");continue;}
        homology_plan::Limits limits{local.size(),100000,static_cast<std::size_t>(local.size()*100000)};
        const auto plan=homology_plan::build(local,pc,limits);
        for(std::size_t i=1;i<local.size();++i){
            if(!d4d_row(local[i].id))continue;
            std::cerr<<"HALIGN4_5D4D\tphase=LOCAL_PLAN"
                     <<"\tread="<<local[i].id<<"\twindow="<<win_idx
                     <<"\tanchors="<<plan.supported_anchors.at(i-1).size()
                     <<"\tlocal_bases="<<local[i].bases.size()<<"\n";
        }
        auto blocks=localBlocks(plan,local);
        // Primary reference partitions are preserved whenever they contain
        // at least one aligned candidate. Recovery never replaces accepted
        // primary sub-block boundaries in that case.
        std::vector<std::vector<homology_plan::Anchor>> alternate_lanes(local.size()-1);
        bool needs_rescue=false;
        if(cfg.rescue_unresolved){
            for(const auto& b:blocks){
                for(const auto& q:b.query)if(!q.candidate)needs_rescue=true;
            }
            if(needs_rescue){
                auto alt_cfg=pc;alt_cfg.k=9;alt_cfg.allow_short_k=true;
                const auto alt=homology_plan::build(local,alt_cfg,limits);
                alternate_lanes=alt.supported_anchors;
                // Only if ALL primary blocks are unsupported may we use
                // alternate partition boundaries. Otherwise preserve them.
                bool primary_has_candidate=false;
                for(const auto& b:blocks)
                    for(const auto& q:b.query)if(q.candidate)primary_has_candidate=true;
                if(!primary_has_candidate){
                    auto alternative_blocks=localBlocks(alt,local);
                    if(alternative_blocks.size()>blocks.size())
                        blocks=std::move(alternative_blocks);
                }
            }
        }
        // HALIGN4_5D4R_SPLIT: subdivide only a too-large, *unsupported* primary
        // block, after independent full-length high-identity and unique-seed checks.
        // Accepted primary blocks and native planner boundaries stay unchanged.
        if(d4r_enabled){
            std::vector<Block> subdivisions;
            for(const auto& original_block:blocks){
                const Pos len=original_block.to-original_block.from;
                bool already_supported=false;
                for(const auto& q:original_block.query)if(q.candidate)already_supported=true;
                bool ok=false;
                if(!already_supported && len>cfg.local_max_bases){
                    const Pos ref_global=w.from+original_block.from;
                    const Pos ref_end=w.from+original_block.to;
                    const std::string_view rfrag(local[0].bases.data()+original_block.from,
                                                  static_cast<std::size_t>(len));
                    for(std::size_t i=1;i<local.size();++i){
                        if(ref_global<global_begin[i] || ref_end<global_begin[i] ||
                           ref_end-global_begin[i]>local[i].bases.size() ||
                           ref_global<stage.cursor(index[i]))continue;
                        const auto qo=static_cast<std::size_t>(ref_global-global_begin[i]);
                        if(high_identity_local::supported(rfrag,
                             std::string_view(local[i].bases).substr(qo,static_cast<std::size_t>(len)),
                             local[0].bases,local[i].bases,
                             static_cast<std::size_t>(original_block.from),qo)){
                            ok=true;break;
                        }
                    }
                }
                if(!ok){subdivisions.push_back(original_block);continue;}
                // Guard the pre-existing budget, never raise local_max_bases.
                const Pos pieces=(len+cfg.local_max_bases-1)/cfg.local_max_bases;
                for(Pos i=0;i<pieces;++i){
                    Block part;
                    part.from=original_block.from+(len*i)/pieces;
                    part.to=original_block.from+(len*(i+1))/pieces;
                    part.query.resize(original_block.query.size());
                    subdivisions.push_back(std::move(part));
                }
                std::cerr<<"HALIGN4_5D4R\tphase=SPLIT\twindow="<<win_idx
                         <<"\tfrom="<<(w.from+original_block.from)<<"\tto="<<(w.from+original_block.to)
                         <<"\tpieces="<<pieces<<'\n';
            }
            blocks=std::move(subdivisions);
        }
        // Stage3: virtual OPERATION-only subdivisions, for entirely unsupported
        // overlarge reference blocks. No permanent physical segmentation, no
        // edits to already supported blocks, no change to divergence rescue.
        if(s3_enabled){
            std::vector<Block> work;
            work.reserve(blocks.size()+4);
            for(const auto& original:blocks){
                bool supported=false;
                for(const auto& q:original.query)if(q.candidate)supported=true;
                if(supported || original.to-original.from<=cfg.local_max_bases){
                    work.push_back(original);continue;
                }
                const auto parts=stage3_local::logical_parts(
                    original.from,original.to,cfg.local_max_bases);
                if(parts.size()<2){work.push_back(original);continue;}
                ++s3_splits;s3_logical_parts+=parts.size();
                for(const auto& interval:parts){
                    Block part;
                    part.from=interval.first;part.to=interval.second;
                    part.query.resize(original.query.size());
                    work.push_back(std::move(part));
                }
                std::cerr<<"HALIGN4_STAGE3_LOCAL"
                         <<"\tphase=LOGICAL_SPLIT\twindow="<<win_idx
                         <<"\tfrom="<<(w.from+original.from)
                         <<"\tto="<<(w.from+original.to)
                         <<"\tparts="<<parts.size()<<'\n';
            }
            blocks=std::move(work);
        }
        // For >=3 present participants, subdivide virtual local operations
        // that exceed the conservative 3kb multiway work budget. A subdivided
        // block's old projection is NOT blindly inherited: all rows must
        // independently recover collinear unique-seed evidence.
        // Original DNA is not segmented. Macrocontext views are not changed.
        if(mw_enabled && local.size()>=3){
            std::vector<Block> work;
            work.reserve(blocks.size()*2);
            for(const auto& original:blocks){
                if(original.to-original.from<=3000){
                    work.push_back(original);continue;
                }
                const auto parts=stage3_local::logical_parts(original.from,
                    original.to,3000);
                if(parts.size()<2){work.push_back(original);continue;}
                ++mw_virtual_splits;mw_short_parts+=parts.size();
                for(const auto& interval:parts){
                    Block part;
                    part.from=interval.first;part.to=interval.second;
                    part.query.resize(original.query.size());
                    work.push_back(std::move(part));
                }
            }
            blocks=std::move(work);
        }
        for(std::size_t b=0;b<blocks.size();++b){
            std::vector<std::size_t> mw_rows;
            std::vector<std::size_t> mb_rows; // only this block's proposals
            const auto& block=blocks[b];
            const auto ref0=w.from+block.from,ref1=w.from+block.to;
            for(std::size_t i=1;i<local.size();++i){
                if(!d4d_row(local[i].id))continue;
                const auto& q=block.query.at(i-1);
                std::cerr<<"HALIGN4_5D4D\tphase=BLOCK_PLAN"
                         <<"\tread="<<local[i].id
                         <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                         <<"\tref_from="<<ref0<<"\tref_to="<<ref1
                         <<"\tq_from="<<q.from<<"\tq_to="<<q.to
                         <<"\tstate="<<(q.candidate?"BLOCK_CANDIDATE":"BLOCK_NO_CANDIDATE")<<"\n";
            }
            if(ref0!=stage.cursor(0) || ref1>w.to)throw std::runtime_error("local/global reference block boundary mismatch");
            const auto block_target=std::to_string(win_idx)+":"+std::to_string(b+1);
            const bool triple_publish_here=triple_publish_requested &&
                triple_publish_target==block_target;
            if(triple_publish_here)triple_target_seen=true;
            bool publish_here=publish_requested && !auto_requested &&
                publish_targets.count(block_target)!=0;
            if(publish_here)seen_targets.insert(block_target);
            std::vector<std::size_t> chosen{0};
            std::vector<Pos> begins{ref0}, ends{ref1};
            std::vector<bool> rescued{false};
            std::vector<native_msa::Sequence> dna{{local[0].id,local[0].bases.substr(block.from,block.to-block.from)}};
            std::size_t total=dna[0].bases.size();
            if(d4q_enabled && d4e_enabled && total>cfg.local_max_bases){
                std::cerr<<"HALIGN4_5D4Q	phase=BLOCK_TOO_LONG"
                         <<"	window="<<win_idx<<"	block="<<(b+1)
                         <<"	ref_from="<<ref0<<"	ref_to="<<ref1
                         <<"	ref_bases="<<total
                         <<"	local_max_bases="<<cfg.local_max_bases<<'\n';
            }
            if(total<=cfg.local_max_bases){
                for(std::size_t i=1;i<local.size();++i){
                    auto q=block.query[i-1];
                    bool is_rescued=false;
                    if(!q.candidate && cfg.rescue_unresolved){
                        const auto proposal=projectRescueRange(
                            alternate_lanes[i-1],local[0].bases,local[i].bases,
                            static_cast<std::uint32_t>(block.from),
                            static_cast<std::uint32_t>(block.to));
                        if(proposal){
                            q.from=proposal->query_start;
                            q.to=proposal->query_end;
                            q.candidate=true;
                            is_rescued=true;
                        }
                    }
                    // A missing LOCAL block can be recruited even when its
                    // 64kb WINDOW already had a candidate (5D.4V blind spot).
                    // Only existing Stage-accepted blocks support geometry.
                    if(mb_enabled && !q.candidate){
                        ++mb_checked;
                        const auto r=index[i];
                        const auto guess=macro_block_feedback::predict(
                            *virtual_macro_plan,static_cast<std::size_t>(win_idx-1),
                            r,ref0,ref1,stage.cursor(r),fasta.reads()[r].bases,
                            cfg.local_max_bases);
                        if(!guess){
                            ++mb_no_support;
                        }else if(guess->from<global_begin[i] ||
                                 guess->to<guess->from ||
                                 guess->to-global_begin[i]>local[i].bases.size()){
                            ++mb_rejected;
                        }else{
                            const auto gate=macro_block_feedback::validate(
                                local[0].bases,local[i].bases,block.from,block.to,
                                guess->from-global_begin[i]);
                            if(!gate.safe){
                                ++mb_rejected;
                            }else{
                                q.from=guess->from-global_begin[i];
                                q.to=guess->to-global_begin[i];
                                q.candidate=true;
                                is_rescued=true;
                                mb_rows.push_back(r);
                                ++mb_proposed;
                                std::cerr<<"HALIGN4_MACRO_BLOCK_FEEDBACK"
                                         <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                                         <<"\tread="<<local[i].id
                                         <<"\tref_from="<<ref0<<"\tref_to="<<ref1
                                         <<"\tquery_from="<<guess->from
                                         <<"\tquery_to="<<guess->to
                                         <<"\taccepted_flanks="<<guess->accepted_support
                                         <<"\tunique_witnesses="<<gate.witnesses
                                         <<"\tidentity_milli="<<(1000*gate.matching/(gate.matching+gate.differing))
                                         <<"\tstatus=GATED_LOCAL_CANDIDATE_NOT_YET_ACCEPTED"<<'\n';
                            }
                        }
                    }
                    // Multi-participant hypotheses from independent unique,
                    // collinear 31-mers in the loaded virtual windows.
                    // Never force a five-way ungapped MSA; native abPOA handles
                    // SNPs and real indels after normal budget/postchecks.
                    const auto mw_read=index[i];
                    const auto mw_cursor=stage.cursor(mw_read);
                    // A primary 'candidate=true' may still be unusable because
                    // it points behind the cursor, past the loaded window or
                    // over budget. Such cases also caused LOCAL_NO_SAFE_CANDIDATE.
                    const bool mw_primary_usable=q.candidate &&
                        q.to>q.from && q.to<=local[i].bases.size() &&
                        q.from<=local[i].bases.size() &&
                        global_begin[i]+q.from>=mw_cursor &&
                        q.to-q.from<=cfg.local_max_bases &&
                        q.to-q.from<=cfg.local_max_total_bases-total;
                    if(mw_enabled && !mw_primary_usable){
                        const auto r=mw_read;
                        const auto cursor=mw_cursor;
                        ++mw_checked;
                        if(q.candidate)++mw_replaced_unsuitable;
                        if(cursor<=global_begin[i]+local[i].bases.size()){
                            const auto local_cursor=cursor>global_begin[i]
                                ?cursor-global_begin[i]:Pos(0);
                            const auto proposal=multiway_recruit::propose(
                                local[0].bases,local[i].bases,
                                block.from,block.to,local_cursor,
                                cfg.local_max_bases);
                            if(proposal){
                                q.from=proposal->from;q.to=proposal->to;
                                q.candidate=true;is_rescued=true;
                                mw_rows.push_back(r);++mw_proposed;
                                std::cerr<<"HALIGN4_MULTIWAY_LOCAL"
                                         <<"\tphase=PROPOSED\twindow="<<win_idx
                                         <<"\tblock="<<(b+1)
                                         <<"\tread="<<local[i].id
                                         <<"\tref_from="<<ref0<<"\tref_to="<<ref1
                                         <<"\tquery_from="<<(global_begin[i]+q.from)
                                         <<"\tquery_to="<<(global_begin[i]+q.to)
                                         <<"\tunique_seeds="<<proposal->unique_seeds
                                         <<"\tstatus=SUBJECT_TO_NATIVE_VALIDATION"<<'\n';
                            }else ++mw_rejected;
                        }else ++mw_rejected;
                    }
                    if(d4d_row(local[i].id)){
                        std::cerr<<"HALIGN4_5D4D\tphase=RECRUIT"
                                 <<"\tread="<<local[i].id
                                 <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                                 <<"\tstate="<<(q.candidate ?
                                   (is_rescued?"RESCUED_CANDIDATE":"PRIMARY_CANDIDATE"):
                                   "NO_BLOCK_PROPOSAL")<<"\n";
                    }
                    // HALIGN4_5D4R_CANDIDATE: attempt only missing proposals.
                    // Same-index location is a HYPOTHESIS, verified by >=99.5%
                    // direct identity and multiple distributed unique 31-mers.
                    if(d4r_enabled && !q.candidate && ref0>=global_begin[i] &&
                       ref1>=global_begin[i] &&
                       ref1-global_begin[i]<=local[i].bases.size() &&
                       ref0>=stage.cursor(index[i])){
                        const auto qo=static_cast<std::size_t>(ref0-global_begin[i]);
                        const auto n=static_cast<std::size_t>(ref1-ref0);
                        if(high_identity_local::supported(
                             dna[0].bases,std::string_view(local[i].bases).substr(qo,n),
                             local[0].bases,local[i].bases,
                             static_cast<std::size_t>(block.from),qo)){
                            q.from=qo;q.to=qo+n;q.candidate=true;is_rescued=true;
                            std::cerr<<"HALIGN4_5D4R\tphase=CANDIDATE\tread="
                                     <<local[i].id<<"\twindow="<<win_idx
                                     <<"\tblock="<<(b+1)<<"\tfrom="<<ref0<<"\tto="<<ref1<<'\n';
                        }
                    }
                    if(d4q_enabled && d4e_enabled && !q.candidate){
                        // Same-global-index inspection is an external diagnostic
                        // hypothesis, NEVER used to recruit or accept a read.
                        const Pos predicted_start=ref0;
                        const Pos predicted_end=ref1;
                        std::uint64_t compared=0, identical=0;
                        const bool in_bounds=(predicted_start>=global_begin[i] &&
                            predicted_end>=predicted_start &&
                            predicted_end-global_begin[i]<=local[i].bases.size());
                        if(in_bounds){
                            const auto offset=static_cast<std::size_t>(predicted_start-global_begin[i]);
                            const auto length=static_cast<std::size_t>(predicted_end-predicted_start);
                            for(std::size_t p=0;p<length;++p){
                                const char x=local[0].bases[static_cast<std::size_t>(block.from)+p];
                                const char y=local[i].bases[offset+p];
                                if(x=='N'||y=='N')continue;
                                ++compared;
                                if(x==y)++identical;
                            }
                        }
                        const Pos predicted_q_start=predicted_start;
                        const bool cursor_ok=predicted_q_start>=stage.cursor(index[i]);
                        std::cerr<<"HALIGN4_5D4Q\tphase=NO_CANDIDATE"
                                 <<"\tread="<<local[i].id
                                 <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                                 <<"\tref_from="<<ref0<<"\tref_to="<<ref1
                                 <<"\tpred_same_index_in_bounds="<<(in_bounds?1:0)
                                 <<"\tpred_same_index_cursor_ok="<<(cursor_ok?1:0)
                                 <<"\tcompared="<<compared<<"\tidentical="<<identical<<'\n';
                    }
                    if(!q.candidate)continue;
                    ++stats.local_candidate_rows;
                    const auto r=index[i];
                    const auto start=global_begin[i]+q.from,stop=global_begin[i]+q.to;
                    if(start<stage.cursor(r)||stop<=start){
                        if(d4d_row(local[i].id))
                            std::cerr<<"HALIGN4_5D4D\tphase=RECRUIT"
                                     <<"\tread="<<local[i].id
                                     <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                                     <<"\tstate=CURSOR_OR_EMPTY_REJECT\n";
                        continue;
                    }
                    if(stop-start>cfg.local_max_bases || stop-start>cfg.local_max_total_bases-total){
                        if(d4d_row(local[i].id))
                            std::cerr<<"HALIGN4_5D4D\tphase=RECRUIT"
                                     <<"\tread="<<local[i].id
                                     <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                                     <<"\tstate=LOCAL_BUDGET_REJECT\n";
                        ++stats.skipped_budget;continue;
                    }
                    if(d4d_row(local[i].id))
                        std::cerr<<"HALIGN4_5D4D\tphase=RECRUIT"
                                 <<"\tread="<<local[i].id
                                 <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                                 <<"\tq_from="<<start<<"\tq_to="<<stop
                                 <<"\tstate=SELECTED_BEFORE_LOCAL_MSA\n";
                    chosen.push_back(r);begins.push_back(start);ends.push_back(stop);
                    rescued.push_back(is_rescued || w.query[r-1].rescued);
                    dna.push_back({local[i].id,local[i].bases.substr(q.from,q.to-q.from)});
                    total+=q.to-q.from;
                }
            }else ++stats.skipped_budget;
            if(chosen.size()<2){stage.privateRegion(0,ref1,win_idx,b+1,"LOCAL_NO_SAFE_CANDIDATE");continue;}
            native_msa::Options options;
            options.max_sequences=cfg.max_reads;
            options.max_sequence_bases=cfg.local_max_bases;
            options.max_total_bases=cfg.local_max_total_bases;
            // A prepared 5D2E join remains local to this block until all checks pass.
            // Stage is mutated only once via accepted(), not once per half.
            std::optional<native_msa::Alignment> prepared_join;
            bool triple_attempted=false,triple_prepared=false,triple_feasible=false;
            bool triple_auto_selected=false;
            // PR3D.4D.5C: optional estimated work guard (NOT a hard RSS cap).
            // Drop only newly recruited query rows first; accepted primary
            // projections are never rewritten. If still above cap, keep the
            // whole reference interval private instead of asserting homology.
            if (cfg.max_rescue_work_cells != 0) {
                auto estimate=local_work_budget::estimate(dna);
                const bool over_budget=!local_work_budget::permitted(
                    estimate,cfg.max_rescue_work_cells);
                const bool rescued_auto_candidate=auto_requested && !estimate.overflow &&
                    chosen.size()>=3 && over_budget &&
                    std::any_of(rescued.begin()+1,rescued.end(),[](bool x){return x;});
                const bool primary_auto_candidate=primary_auto_requested &&
                    !estimate.overflow && chosen.size()>=3 && over_budget &&
                    std::none_of(rescued.begin()+1,rescued.end(),[](bool x){return x;});
                const bool auto_candidate=rescued_auto_candidate || primary_auto_candidate;
                // Attempts are charged only when a budget-feasible cut exists.
                if(auto_candidate)++auto_eligible;
                if(primary_auto_candidate)++primary_eligible;
                // PR3D.4D.5D.2A: observational only; never changes selections.
                if (!local_work_budget::permitted(estimate,cfg.max_rescue_work_cells)) {
                    const auto ref_mid=block.from+(block.to-block.from)/2;
                    std::cerr << "PR3D4D5D_ANCHOR_AUDIT\tphase=BLOCK"
                              << "\twindow=" << win_idx
                              << "\tblock=" << (b+1)
                              << "\tref_local_from=" << block.from
                              << "\tref_local_to=" << block.to
                              << "\tref_local_mid=" << ref_mid
                              << "\trows=" << chosen.size()
                              << "\tcap=" << cfg.max_rescue_work_cells
                              << "\tcells=" << estimate.pair_cells << '\n';
                    for (std::size_t j=1;j<chosen.size();++j) {
                        const auto it=std::find(index.begin(),index.end(),chosen[j]);
                        if (it==index.end()) {
                            std::cerr << "PR3D4D5D_ANCHOR_AUDIT\tphase=INDEX_MISSING"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tread_index=" << chosen[j] << '\n';
                            continue;
                        }
                        const auto local_i=static_cast<std::size_t>(it-index.begin());
                        if (local_i==0 || local_i>plan.supported_anchors.size() ||
                            local_i>alternate_lanes.size()) {
                            std::cerr << "PR3D4D5D_ANCHOR_AUDIT\tphase=LANE_MISSING"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tread_index=" << chosen[j] << '\n';
                            continue;
                        }
                        const auto q0=begins[j]-global_begin[local_i];
                        const auto q1=ends[j]-global_begin[local_i];
                        const auto span=block.to-block.from;
                        auto summarize=[&](const char* lane_name,
                                           const std::vector<homology_plan::Anchor>& lane) {
                            std::size_t quadrants[4]={0,0,0,0};
                            std::size_t inside=0;
                            bool have_nearest=false;
                            std::uint32_t nearest_ref=0,nearest_q=0;
                            std::uint64_t nearest_distance=0;
                            for(const auto& a:lane) {
                                if(a.reference<block.from || a.reference>=block.to ||
                                   a.query<q0 || a.query>=q1)continue;
                                ++inside;
                                auto quadrant=static_cast<std::size_t>(
                                    (4ULL*(a.reference-block.from))/span);
                                if(quadrant>3)quadrant=3;
                                ++quadrants[quadrant];
                                const auto distance=a.reference>=ref_mid
                                    ? static_cast<std::uint64_t>(a.reference-ref_mid)
                                    : static_cast<std::uint64_t>(ref_mid-a.reference);
                                if(!have_nearest || distance<nearest_distance) {
                                    have_nearest=true;
                                    nearest_distance=distance;
                                    nearest_ref=a.reference;
                                    nearest_q=a.query;
                                }
                            }
                            std::cerr << "PR3D4D5D_ANCHOR_AUDIT\tphase=LANE"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tread_index=" << chosen[j]
                                      << "\tread_id=" << dna[j].id
                                      << "\trescued=" << (rescued[j]?1:0)
                                      << "\tlane=" << lane_name
                                      << "\tquery_local_from=" << q0
                                      << "\tquery_local_to=" << q1
                                      << "\tanchors_in_block=" << inside
                                      << "\tquarters=" << quadrants[0] << ',' << quadrants[1]
                                      << ',' << quadrants[2] << ',' << quadrants[3];
                            if(have_nearest)
                                std::cerr << "\tnearest_ref_local=" << nearest_ref
                                          << "\tnearest_query_local=" << nearest_q
                                          << "\tnearest_mid_distance=" << nearest_distance;
                            else std::cerr << "\tnearest_ref_local=NA"
                                           << "\tnearest_query_local=NA"
                                           << "\tnearest_mid_distance=NA";
                            std::cerr << '\n';
                        };
                        summarize("primary",plan.supported_anchors[local_i-1]);
                        summarize("alternate",alternate_lanes[local_i-1]);
                    }
                    // PR3D.4D.5D.2B: diagnostic-only joint midpoint geometry.
                    // No edits to chosen/dna/Stage, no claim of verified homology.
                    const std::uint64_t cut_ref_left=ref_mid-block.from;
                    const std::uint64_t cut_ref_right=block.to-ref_mid;
                    std::uint64_t left_prior=cut_ref_left,right_prior=cut_ref_right;
                    std::uint64_t left_cells=0,right_cells=0;
                    bool joint_ok=(cut_ref_left>=1024 && cut_ref_right>=1024);
                    std::string refusal=joint_ok ? "NONE" : "REFERENCE_SEGMENT_SHORT";
                    for(std::size_t j=1;j<chosen.size();++j) {
                        const auto it=std::find(index.begin(),index.end(),chosen[j]);
                        if(it==index.end()) {
                            joint_ok=false;
                            if(refusal=="NONE")refusal="INDEX_MISSING";
                            continue;
                        }
                        const auto local_i=static_cast<std::size_t>(it-index.begin());
                        if(local_i==0 || local_i>plan.supported_anchors.size() ||
                           local_i>alternate_lanes.size()) {
                            joint_ok=false;
                            if(refusal=="NONE")refusal="LANE_MISSING";
                            continue;
                        }
                        const auto& anchors=rescued[j] ? alternate_lanes[local_i-1]
                                                       : plan.supported_anchors[local_i-1];
                        const auto q_begin=static_cast<std::int64_t>(begins[j]-global_begin[local_i]);
                        const auto q_end=static_cast<std::int64_t>(ends[j]-global_begin[local_i]);
                        const homology_plan::Anchor *left=nullptr,*right=nullptr;
                        for(const auto& a:anchors) {
                            if(a.reference<block.from || a.reference>=block.to ||
                               static_cast<std::int64_t>(a.query)<q_begin ||
                               static_cast<std::int64_t>(a.query)>=q_end) continue;
                            if(a.reference<=ref_mid)left=&a;
                            else {right=&a;break;}
                        }
                        bool row_ok=left && right;
                        std::string row_reason=row_ok ? "NONE" : "NO_TWO_SIDED_BRACKET";
                        std::int64_t q_cut=-1;
                        std::uint64_t q_left=0,q_right=0;
                        std::uint64_t ld=0,rd=0;
                        std::int64_t dleft=0,dright=0;
                        if(row_ok) {
                            ld=ref_mid-left->reference;
                            rd=right->reference-ref_mid;
                            dleft=static_cast<std::int64_t>(left->query)-left->reference;
                            dright=static_cast<std::int64_t>(right->query)-right->reference;
                            if(ld>1000 || rd>1000) {
                                row_ok=false;row_reason="BRACKET_TOO_FAR";
                            } else if(dleft!=dright) {
                                // An indel between flanks makes a midpoint cut ambiguous.
                                row_ok=false;row_reason="OFFSET_CHANGE_ACROSS_CUT";
                            } else {
                                q_cut=static_cast<std::int64_t>(ref_mid)+dleft;
                                if(q_cut<=q_begin || q_cut>=q_end) {
                                    row_ok=false;row_reason="PROJECTED_CUT_OUT_OF_RANGE";
                                } else {
                                    q_left=static_cast<std::uint64_t>(q_cut-q_begin);
                                    q_right=static_cast<std::uint64_t>(q_end-q_cut);
                                    if(q_left<1024 || q_right<1024) {
                                        row_ok=false;row_reason="QUERY_SEGMENT_SHORT";
                                    }
                                }
                            }
                        }
                        std::cerr << "PR3D4D5D_SPLIT_AUDIT\tphase=ROW"
                                  << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                  << "\tread_id=" << dna[j].id
                                  << "\tlane=" << (rescued[j]?"alternate":"primary")
                                  << "\tref_cut_local=" << ref_mid
                                  << "\tleft_ref=" << (left?std::to_string(left->reference):"NA")
                                  << "\tright_ref=" << (right?std::to_string(right->reference):"NA")
                                  << "\tleft_distance=" << (left?std::to_string(ld):"NA")
                                  << "\tright_distance=" << (right?std::to_string(rd):"NA")
                                  << "\tdelta_left=" << (left?std::to_string(dleft):"NA")
                                  << "\tdelta_right=" << (right?std::to_string(dright):"NA")
                                  << "\tquery_cut_local=" << (q_cut>=0?std::to_string(q_cut):"NA")
                                  << "\tdecision=" << (row_ok?"PROVISIONAL":"REFUSED")
                                  << "\treason=" << row_reason << '\n';
                        if(!row_ok) {
                            joint_ok=false;
                            if(refusal=="NONE")refusal=row_reason;
                        } else {
                            // Pair product sums; small bounded segments, checked anyway.
                            std::uint64_t product=0;
                            if(!local_work_budget::checked_mul(q_left,left_prior,product) ||
                               !local_work_budget::checked_add(left_cells,product,left_cells) ||
                               !local_work_budget::checked_add(left_prior,q_left,left_prior) ||
                               !local_work_budget::checked_mul(q_right,right_prior,product) ||
                               !local_work_budget::checked_add(right_cells,product,right_cells) ||
                               !local_work_budget::checked_add(right_prior,q_right,right_prior)) {
                                joint_ok=false;
                                if(refusal=="NONE")refusal="COST_OVERFLOW";
                            }
                        }
                    }
                    if(joint_ok && (left_cells>cfg.max_rescue_work_cells ||
                                    right_cells>cfg.max_rescue_work_cells)) {
                        joint_ok=false;refusal="SEGMENT_WORK_CAP";
                    }
                    std::cerr << "PR3D4D5D_SPLIT_AUDIT\tphase=BLOCK"
                              << "\twindow=" << win_idx << "\tblock=" << (b+1)
                              << "\tref_cut_local=" << ref_mid
                              << "\tleft_estimated_cells=" << left_cells
                              << "\tright_estimated_cells=" << right_cells
                              << "\tdecision=" << (joint_ok?"GEOMETRY_CANDIDATE_ONLY":"REFUSED")
                              << "\treason=" << refusal << '\n';
                }
                // PR3D.4D.5D.2C: anchor-derived split-point SEARCH AUDIT ONLY.
                // No native_msa calls, Stage writes, row changes, or oracle inputs.
                if (!local_work_budget::permitted(estimate,cfg.max_rescue_work_cells) &&
                    chosen.size()>=3 && !estimate.overflow) {
                    struct SearchLane {
                        const std::vector<homology_plan::Anchor>* anchors;
                        std::size_t chosen_index;
                        std::size_t local_index;
                        std::int64_t query_begin;
                        std::int64_t query_end;
                    };
                    std::vector<SearchLane> search_lanes;
                    std::string search_refusal="NONE";
                    for(std::size_t j=1;j<chosen.size();++j) {
                        const auto ix=std::find(index.begin(),index.end(),chosen[j]);
                        if(ix==index.end()) {search_refusal="INDEX_MISSING";break;}
                        const auto li=static_cast<std::size_t>(ix-index.begin());
                        if(li==0 || li>plan.supported_anchors.size() ||
                           li>alternate_lanes.size() || li>=global_begin.size()) {
                            search_refusal="LANE_MISSING";break;
                        }
                        if(begins[j]<global_begin[li] || ends[j]<begins[j] ||
                           ends[j]<global_begin[li]) {
                            search_refusal="QUERY_COORDINATES_INVALID";break;
                        }
                        const auto& anchors=rescued[j] ? alternate_lanes[li-1]
                                                       : plan.supported_anchors[li-1];
                        bool monotone=true;
                        for(std::size_t k=1;k<anchors.size();++k) {
                            if(anchors[k-1].reference>=anchors[k].reference ||
                               anchors[k-1].query>=anchors[k].query) {
                                monotone=false;break;
                            }
                        }
                        if(!monotone) {search_refusal="NONMONOTONE_ANCHORS";break;}
                        search_lanes.push_back(SearchLane{
                            &anchors,j,li,
                            static_cast<std::int64_t>(begins[j]-global_begin[li]),
                            static_cast<std::int64_t>(ends[j]-global_begin[li])
                        });
                    }
                    const auto span=block.to-block.from;
                    const std::uint64_t ref_mid=block.from+span/2;
                    // Restrict proposals to middle 50% of the block, with 1024 bp
                    // on each side. This is a candidate-screening policy only.
                    const std::uint64_t low=(span>=2048)
                        ? std::max<std::uint64_t>(block.from+1024,block.from+span/4) : 0;
                    const std::uint64_t high=(span>=2048)
                        ? std::min<std::uint64_t>(block.to-1024,block.to-span/4) : 0;
                    std::vector<std::uint32_t> positions;
                    if(search_refusal=="NONE" && span>=2048 && low<=high) {
                        positions.push_back(static_cast<std::uint32_t>(ref_mid));
                        for(const auto& lane:search_lanes) {
                            bool seen=false;
                            std::uint32_t previous=0;
                            for(const auto& a:*lane.anchors) {
                                if(a.reference<block.from || a.reference>=block.to ||
                                   static_cast<std::int64_t>(a.query)<lane.query_begin ||
                                   static_cast<std::int64_t>(a.query)>=lane.query_end)continue;
                                if(seen) {
                                    const auto midpoint=previous+(a.reference-previous)/2;
                                    if(midpoint>=low && midpoint<=high)positions.push_back(midpoint);
                                }
                                previous=a.reference;seen=true;
                            }
                        }
                        std::sort(positions.begin(),positions.end());
                        positions.erase(std::unique(positions.begin(),positions.end()),positions.end());
                        // Predictable bound on diagnostic CPU cost.
                        if(positions.size()>256) {
                            std::vector<std::uint32_t> sample;
                            sample.reserve(256);
                            for(std::size_t t=0;t<256;++t)
                                sample.push_back(positions[t*(positions.size()-1)/255]);
                            positions=std::move(sample);
                        }
                    } else if(search_refusal=="NONE") search_refusal="REFERENCE_SEGMENT_SHORT";
                    std::size_t geometry_ok=0, budget_ok=0;
                    bool have_best=false;
                    std::uint32_t best_cut=0;
                    std::uint64_t best_left=0,best_right=0,best_bracket=0;
                    std::vector<std::int64_t> best_queries;
                    for(const auto cut:positions) {
                        const auto ref_left=static_cast<std::uint64_t>(cut)-block.from;
                        const auto ref_right=static_cast<std::uint64_t>(block.to)-cut;
                        std::uint64_t lp=ref_left,rp=ref_right,lc=0,rc=0,bracket=0;
                        bool valid=(ref_left>=1024 && ref_right>=1024);
                        std::vector<std::int64_t> qcuts;
                        for(const auto& lane:search_lanes) {
                            const homology_plan::Anchor *left=nullptr,*right=nullptr;
                            for(const auto& a:*lane.anchors) {
                                if(a.reference<block.from || a.reference>=block.to ||
                                   static_cast<std::int64_t>(a.query)<lane.query_begin ||
                                   static_cast<std::int64_t>(a.query)>=lane.query_end)continue;
                                if(a.reference<=cut) left=&a;
                                else {right=&a;break;}
                            }
                            if(!left || !right) {valid=false;break;}
                            const auto dl=static_cast<std::uint64_t>(cut-left->reference);
                            const auto dr=static_cast<std::uint64_t>(right->reference-cut);
                            const auto delta_left=static_cast<std::int64_t>(left->query)-left->reference;
                            const auto delta_right=static_cast<std::int64_t>(right->query)-right->reference;
                            if(dl>1000 || dr>1000 || delta_left!=delta_right) {valid=false;break;}
                            const auto qcut=static_cast<std::int64_t>(cut)+delta_left;
                            if(qcut-lane.query_begin<1024 || lane.query_end-qcut<1024) {valid=false;break;}
                            const auto qleft=static_cast<std::uint64_t>(qcut-lane.query_begin);
                            const auto qright=static_cast<std::uint64_t>(lane.query_end-qcut);
                            std::uint64_t product=0;
                            if(!local_work_budget::checked_mul(qleft,lp,product) ||
                               !local_work_budget::checked_add(lc,product,lc) ||
                               !local_work_budget::checked_add(lp,qleft,lp) ||
                               !local_work_budget::checked_mul(qright,rp,product) ||
                               !local_work_budget::checked_add(rc,product,rc) ||
                               !local_work_budget::checked_add(rp,qright,rp) ||
                               !local_work_budget::checked_add(bracket,dl+dr,bracket)) {
                                valid=false;break;
                            }
                            qcuts.push_back(qcut);
                        }
                        if(!valid || qcuts.size()!=search_lanes.size())continue;
                        ++geometry_ok;
                        if(lc>cfg.max_rescue_work_cells || rc>cfg.max_rescue_work_cells)continue;
                        ++budget_ok;
                        const auto worst=std::max(lc,rc);
                        const auto best_worst=std::max(best_left,best_right);
                        const auto distance=(cut>ref_mid?cut-ref_mid:ref_mid-cut);
                        const auto best_distance=(best_cut>ref_mid?best_cut-ref_mid:ref_mid-best_cut);
                        if(!have_best || worst<best_worst ||
                           (worst==best_worst && bracket<best_bracket) ||
                           (worst==best_worst && bracket==best_bracket && distance<best_distance) ||
                           (worst==best_worst && bracket==best_bracket && distance==best_distance && cut<best_cut)) {
                            have_best=true;best_cut=cut;best_left=lc;best_right=rc;
                            best_bracket=bracket;best_queries=std::move(qcuts);
                        }
                    }
                    // 5D2L only investigates three-way splits if two-way search
                    // has no budget-feasible cut. No oracle, and no Stage edits.
                    // Keep the existing three-way AUTO rescue policy unchanged.
                    // Primary-only blocks first require independent two-way evidence.
                    const bool triple_auto_candidate=auto_triple_requested && rescued_auto_candidate && !have_best;
                    if(triple_auto_candidate)++triple_auto_eligible;
                    // No unbounded geometry search after the shared attempt limit.
                    const bool triple_auto_here=triple_auto_candidate &&
                        auto_attempted<auto_max_attempts;
                    if(triple_auto_candidate && !triple_auto_here)
                        ++triple_auto_skipped_limit;
                    const bool triple_execute_here=triple_publish_here || triple_auto_here;
                    // PR3D.4D.5D.2I: read-only, explicitly targeted triple-cut
                    // feasibility audit. No abPOA, Stage, oracle, or changes to
                    // the 5D.2H selection. Bounded by the 5D.2C 256 positions.
                    const char* tri_env=std::getenv("HALIGN4_5D2I_TRIPLE_AUDIT");
                    const char* tri_target=std::getenv("HALIGN4_5D2I_TARGET");
                    const bool triple_shadow_here=triple_shadow_requested &&
                        triple_shadow_target==block_target;
                    if((tri_env && std::string(tri_env)=="1" && tri_target &&
                        std::string(tri_target)==block_target) || triple_shadow_here ||
                        (triple_execute_here && auto_candidate)) {
                        struct TriCut {
                            std::uint32_t ref=0;
                            std::vector<std::int64_t> query;
                            std::uint64_t bracket=0;
                        };
                        std::vector<TriCut> good_cuts;
                        for(const auto cut:positions) {
                            TriCut candidate;candidate.ref=cut;
                            bool good=cut>block.from && cut<block.to;
                            for(const auto& lane:search_lanes) {
                                if(!good)break;
                                const homology_plan::Anchor *left=nullptr,*right=nullptr;
                                for(const auto& a:*lane.anchors) {
                                    if(a.reference<block.from || a.reference>=block.to ||
                                       static_cast<std::int64_t>(a.query)<lane.query_begin ||
                                       static_cast<std::int64_t>(a.query)>=lane.query_end)
                                        continue;
                                    if(a.reference<=cut)left=&a;
                                    else {right=&a;break;}
                                }
                                if(!left || !right){good=false;break;}
                                const auto dl=static_cast<std::uint64_t>(cut-left->reference);
                                const auto dr=static_cast<std::uint64_t>(right->reference-cut);
                                const auto delta_left=static_cast<std::int64_t>(left->query)-left->reference;
                                const auto delta_right=static_cast<std::int64_t>(right->query)-right->reference;
                                if(dl>1000 || dr>1000 || delta_left!=delta_right){good=false;break;}
                                const auto qcut=static_cast<std::int64_t>(cut)+delta_left;
                                if(qcut<=lane.query_begin || qcut>=lane.query_end ||
                                   !local_work_budget::checked_add(candidate.bracket,dl+dr,candidate.bracket)){
                                    good=false;break;
                                }
                                candidate.query.push_back(qcut);
                            }
                            if(good && candidate.query.size()==search_lanes.size())
                                good_cuts.push_back(std::move(candidate));
                        }
                        std::size_t triple_geometry_ok=0,triple_budget_ok=0;
                        bool triple_best=false,have_geometry_cost=false;
                        std::uint64_t minimum_geometry_max=0,best_max=0,best_bracket=0;
                        std::uint64_t best_costs[3]={0,0,0};
                        std::uint32_t best_cuts[2]={0,0};
                        std::vector<std::int64_t> best_query_a,best_query_b;
                        for(std::size_t u=0;u<good_cuts.size();++u) {
                            const auto& a=good_cuts[u];
                            for(std::size_t v=u+1;v<good_cuts.size();++v) {
                                const auto& z=good_cuts[v];
                                if(z.ref<=a.ref || a.ref-block.from<1024 ||
                                   z.ref-a.ref<1024 || block.to-z.ref<1024)continue;
                                std::uint64_t prior[3]={
                                    static_cast<std::uint64_t>(a.ref-block.from),
                                    static_cast<std::uint64_t>(z.ref-a.ref),
                                    static_cast<std::uint64_t>(block.to-z.ref)
                                };
                                std::uint64_t cost[3]={0,0,0};
                                bool geom=true;
                                for(std::size_t k=0;k<search_lanes.size();++k){
                                    const auto& lane=search_lanes[k];
                                    const auto qa=a.query[k],qb=z.query[k];
                                    if(qa-lane.query_begin<1024 || qb-qa<1024 ||
                                       lane.query_end-qb<1024){geom=false;break;}
                                    const std::uint64_t spans[3]={
                                        static_cast<std::uint64_t>(qa-lane.query_begin),
                                        static_cast<std::uint64_t>(qb-qa),
                                        static_cast<std::uint64_t>(lane.query_end-qb)
                                    };
                                    for(int t=0;t<3;++t) {
                                        std::uint64_t product=0;
                                        if(!local_work_budget::checked_mul(prior[t],spans[t],product) ||
                                           !local_work_budget::checked_add(cost[t],product,cost[t]) ||
                                           !local_work_budget::checked_add(prior[t],spans[t],prior[t])){
                                            geom=false;break;
                                        }
                                    }
                                    if(!geom)break;
                                }
                                if(!geom)continue;
                                ++triple_geometry_ok;
                                const auto worst=std::max(cost[0],std::max(cost[1],cost[2]));
                                if(!have_geometry_cost || worst<minimum_geometry_max){
                                    minimum_geometry_max=worst;have_geometry_cost=true;
                                }
                                if(worst>cfg.max_rescue_work_cells)continue;
                                ++triple_budget_ok;
                                const auto bracket=a.bracket+z.bracket;
                                if(!triple_best || worst<best_max ||
                                   (worst==best_max && bracket<best_bracket)) {
                                    triple_best=true;best_max=worst;best_bracket=bracket;
                                    best_cuts[0]=a.ref;best_cuts[1]=z.ref;
                                    for(int t=0;t<3;++t)best_costs[t]=cost[t];
                                    best_query_a=a.query;best_query_b=z.query;
                                }
                            }
                        }
                        std::cerr << "PR3D4D5D_TRIPLE_AUDIT\tphase=SUMMARY"
                                  << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                  << "\tindividual_cuts=" << good_cuts.size()
                                  << "\tpairs_geometry_ok=" << triple_geometry_ok
                                  << "\tpairs_budget_ok=" << triple_budget_ok
                                  << "\tmin_geometry_max_cells=" <<
                                     (have_geometry_cost?std::to_string(minimum_geometry_max):"NA")
                                  << "\tcap=" << cfg.max_rescue_work_cells
                                  << "\tdecision=" << (triple_best?"TRIPLE_GEOMETRY_CANDIDATE_ONLY":"REFUSED")
                                  << "\treason=" << (triple_best?"NONE":
                                      (triple_geometry_ok?"SEGMENT_WORK_CAP":"NO_JOINT_THREE_WAY_GEOMETRY")) << '\n';
                        if(triple_execute_here && triple_best)triple_feasible=true;
                        if(triple_auto_here){
                            if(triple_best)++triple_auto_feasible;
                            else ++triple_auto_no_cut;
                        }
                        if((triple_shadow_here || triple_execute_here) && !triple_best){
                            std::cerr << (triple_shadow_here ? "PR3D4D5D_TRIPLE_SHADOW" :
                                          "PR3D4D5D_TRIPLE_PUBLISH") << "\tphase=RESULT"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tdecision=" << (triple_shadow_here?"REFUSED":"FALLBACK_5C")
                                      << "\treason=NO_BUDGET_FEASIBLE_PAIR\n";
                        }
                        if(triple_best){
                            std::cerr << "PR3D4D5D_TRIPLE_AUDIT\tphase=BEST"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tref_cut_a_local=" << best_cuts[0]
                                      << "\tref_cut_b_local=" << best_cuts[1]
                                      << "\tref_cut_a_global=" << (w.from+best_cuts[0])
                                      << "\tref_cut_b_global=" << (w.from+best_cuts[1])
                                      << "\tsegment_cells=" << best_costs[0] << ','
                                      << best_costs[1] << ',' << best_costs[2] << '\n';
                            for(std::size_t k=0;k<search_lanes.size();++k){
                                const auto& lane=search_lanes[k];
                                std::cerr << "PR3D4D5D_TRIPLE_AUDIT\tphase=ROW"
                                          << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                          << "\tread_id=" << dna[lane.chosen_index].id
                                          << "\tquery_cut_a_global=" <<
                                               (static_cast<std::int64_t>(global_begin[lane.local_index])+best_query_a[k])
                                          << "\tquery_cut_b_global=" <<
                                               (static_cast<std::int64_t>(global_begin[lane.local_index])+best_query_b[k])
                                          << '\n';
                            }
                            // PR3D.4D.5D.2K: both modes share the same vetted
                            // candidate, alignment and DNA reconstruction checks.
                            // Publication only takes place via the single existing
                            // Stage::accepted() after complete preparation.
                            if(triple_shadow_here || triple_execute_here){
                                const bool try_publish=triple_execute_here && auto_candidate &&
                                    auto_attempted<auto_max_attempts;
                                if(triple_execute_here && !try_publish){
                                    std::cerr << "PR3D4D5D_TRIPLE_PUBLISH\tphase=RESULT"
                                              << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                              << "\tdecision=FALLBACK_5C\treason="
                                              << (auto_candidate?"ATTEMPT_LIMIT":"INELIGIBLE") << '\n';
                                }
                                if(triple_shadow_here || try_publish){
                                if(try_publish){
                                    ++auto_attempted;
                                    triple_attempted=true;
                                    if(triple_auto_here){
                                        ++triple_auto_attempted;
                                        triple_auto_selected=true;
                                    }
                                    seen_targets.insert(block_target);
                                    std::cerr << "PR3D4D5D_TRIPLE_PUBLISH\tphase=SELECT"
                                              << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                              << "\tdecision=TRY_THREE_SEGMENTS\n";
                                }
                                std::string shadow_reason="NONE";
                                std::array<std::uint64_t,3> actual_cells{{0,0,0}};
                                std::array<std::size_t,3> columns{{0,0,0}};
                                std::array<std::int64_t,3> elapsed_ms{{-1,-1,-1}};
                                std::array<bool,3> valid{{false,false,false}};
                                bool join_valid=false;
                                std::vector<std::array<std::size_t,2>> offset(dna.size());
                                if(search_lanes.size()+1!=dna.size() ||
                                   chosen.size()!=dna.size() || dna.empty() ||
                                   best_query_a.size()!=search_lanes.size() ||
                                   best_query_b.size()!=search_lanes.size() ||
                                   best_cuts[0]<=block.from || best_cuts[1]>=block.to ||
                                   best_cuts[0]>=best_cuts[1] ||
                                   dna[0].bases.size()!=block.to-block.from){
                                    shadow_reason="PLANNER_ROW_INCONSISTENCY";
                                } else {
                                    offset[0]={{best_cuts[0]-block.from,
                                                best_cuts[1]-block.from}};
                                    for(std::size_t k=0;k<search_lanes.size();++k){
                                        const auto& lane=search_lanes[k];
                                        const std::size_t j=k+1;
                                        if(lane.chosen_index!=j ||
                                           best_query_a[k]<=lane.query_begin ||
                                           best_query_b[k]>=lane.query_end ||
                                           best_query_a[k]>=best_query_b[k]){
                                            shadow_reason="INVALID_QUERY_PROJECTION";break;
                                        }
                                        const auto a=best_query_a[k]-lane.query_begin;
                                        const auto z=best_query_b[k]-lane.query_begin;
                                        if(a<=0 || z<=a ||
                                           z>=static_cast<std::int64_t>(dna[j].bases.size())){
                                            shadow_reason="QUERY_OFFSET_OUT_OF_RANGE";break;
                                        }
                                        offset[j]={{static_cast<std::size_t>(a),
                                                    static_cast<std::size_t>(z)}};
                                    }
                                }
                                std::array<std::vector<native_msa::Sequence>,3> segments;
                                if(shadow_reason=="NONE"){
                                    for(std::size_t j=0;j<dna.size();++j){
                                        const auto a=offset[j][0],z=offset[j][1];
                                        if(a<1024 || z-a<1024 || dna[j].bases.size()-z<1024){
                                            shadow_reason="SEGMENT_TOO_SHORT";break;
                                        }
                                        segments[0].push_back({dna[j].id,dna[j].bases.substr(0,a)});
                                        segments[1].push_back({dna[j].id,dna[j].bases.substr(a,z-a)});
                                        segments[2].push_back({dna[j].id,dna[j].bases.substr(z)});
                                    }
                                }
                                if(shadow_reason=="NONE"){
                                    for(std::size_t t=0;t<3;++t){
                                        const auto e=local_work_budget::estimate(segments[t]);
                                        actual_cells[t]=e.pair_cells;
                                        if(!local_work_budget::permitted(e,cfg.max_rescue_work_cells)){
                                            shadow_reason="SEGMENT_WORK_CAP";break;
                                        }
                                        if(e.pair_cells!=best_costs[t]){
                                            shadow_reason="ESTIMATE_DISAGREES_WITH_AUDIT";break;
                                        }
                                    }
                                }
                                if(shadow_reason=="NONE"){
                                    const auto validate=[&](const native_msa::Alignment& a,
                                        const std::vector<native_msa::Sequence>& source) -> bool {
                                        if(!plausible(a,source,cfg.min_reference_identity) ||
                                           a.rows.size()!=source.size())return false;
                                        for(std::size_t j=0;j<source.size();++j){
                                            std::string ungapped;
                                            ungapped.reserve(source[j].bases.size());
                                            for(char c:a.rows[j].bases)if(c!='-')ungapped.push_back(c);
                                            if(ungapped!=source[j].bases)return false;
                                        }
                                        return true;
                                    };
                                    try{
                                        std::vector<std::string> concat(dna.size());
                                        for(std::size_t t=0;t<3;++t){
                                            const auto start=std::chrono::steady_clock::now();
                                            const auto alignment=native_msa::align(segments[t],options);
                                            const auto end=std::chrono::steady_clock::now();
                                            elapsed_ms[t]=std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count();
                                            columns[t]=alignment.columns;
                                            valid[t]=validate(alignment,segments[t]);
                                            if(!valid[t]){
                                                shadow_reason="SEGMENT_VALIDATION_FAILED";break;
                                            }
                                            for(std::size_t j=0;j<dna.size();++j)
                                                concat[j]+=alignment.rows[j].bases;
                                        }
                                        if(valid[0] && valid[1] && valid[2]){
                                            const auto total_columns=columns[0]+columns[1]+columns[2];
                                            if(total_columns>100000 ||
                                               total_columns<columns[0] ||
                                               total_columns<columns[1] ||
                                               total_columns<columns[2]){
                                                shadow_reason="JOIN_COLUMNS_OVERFLOW";
                                            } else {
                                                native_msa::Alignment stitched;
                                                stitched.columns=total_columns;
                                                for(std::size_t j=0;j<dna.size();++j)
                                                    stitched.rows.push_back({dna[j].id,std::move(concat[j])});
                                                join_valid=validate(stitched,dna);
                                                if(!join_valid)shadow_reason="JOIN_VALIDATION_FAILED";
                                                if(join_valid && try_publish){
                                                    // No Stage mutation until every row has
                                                    // passed preflight; spool errors abort publish.
                                                    bool ready=begins.size()==dna.size() &&
                                                        ends.size()==dna.size() &&
                                                        rescued.size()==dna.size() &&
                                                        chosen.size()==dna.size() &&
                                                        begins[0]==ref0 && ends[0]==ref1 &&
                                                        stage.cursor(0)==ref0;
                                                    for(std::size_t j=0;ready && j<dna.size();++j){
                                                        if(chosen[j]>=fasta.reads().size() ||
                                                           begins[j]<stage.cursor(chosen[j]) ||
                                                           ends[j]<begins[j] ||
                                                           ends[j]>fasta.reads()[chosen[j]].bases ||
                                                           ends[j]-begins[j]!=dna[j].bases.size() ||
                                                           dna[j].id!=fasta.reads()[chosen[j]].id)
                                                            ready=false;
                                                        for(std::size_t k=0;ready && k<j;++k)
                                                            if(chosen[k]==chosen[j])ready=false;
                                                    }
                                                    if(ready){
                                                        prepared_join=std::move(stitched);
                                                        triple_prepared=true;
                                                    } else {
                                                        join_valid=false;
                                                        shadow_reason="STAGE_PREFLIGHT_INVALID";
                                                    }
                                                }
                                            }
                                        }
                                    } catch(const std::exception& e){
                                        shadow_reason="NATIVE_ABPOA_EXCEPTION";
                                        std::cerr << (triple_shadow_here?"PR3D4D5D_TRIPLE_SHADOW":
                                                      "PR3D4D5D_TRIPLE_PUBLISH") << "\tphase=EXCEPTION"
                                                  << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                                  << "\twhat=" << e.what() << '\n';
                                    }
                                }
                                std::cerr << (triple_shadow_here?"PR3D4D5D_TRIPLE_SHADOW":
                                              "PR3D4D5D_TRIPLE_PUBLISH") << "\tphase=RESULT"
                                          << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                          << "\tcells=" << actual_cells[0] << ',' << actual_cells[1]
                                          << ',' << actual_cells[2]
                                          << "\tcolumns=" << columns[0] << ',' << columns[1]
                                          << ',' << columns[2]
                                          << "\tms=" << elapsed_ms[0] << ',' << elapsed_ms[1]
                                          << ',' << elapsed_ms[2]
                                          << "\tsegment_valid=" << valid[0] << ',' << valid[1]
                                          << ',' << valid[2]
                                          << "\tjoin_valid=" << join_valid
                                          << "\tdecision=" << (triple_shadow_here ?
                                              (join_valid?"SHADOW_STRUCTURAL_PASS":"REFUSED") :
                                              (triple_prepared?"PREPARED":"FALLBACK_5C"))
                                          << "\treason=" << shadow_reason << '\n';
                                } // shadow or budgeted triple publication
                            }
                        }
                    }
                    // PR3D.4D.5D.2H: refuse unfundable splits before consuming
                    // the limited native-abPOA attempt budget. No loosened
                    // geometry guard, no oracle labels and no Stage mutation.
                    if(primary_auto_candidate){
                        if(have_best)++primary_feasible;
                        else ++primary_blocked;
                    }
                    if(auto_candidate && !triple_attempted && !prepared_join){
                        if(triple_auto_candidate && !triple_auto_here){
                            ++auto_skipped_limit;
                            std::cerr << "PR3D4D5D_AUTO\tphase=SKIP"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tdecision=ATTEMPT_LIMIT\n";
                        } else if(triple_execute_here && triple_feasible &&
                           auto_attempted>=auto_max_attempts){
                            ++auto_skipped_limit;
                            std::cerr << "PR3D4D5D_AUTO\tphase=SKIP"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tdecision=ATTEMPT_LIMIT\n";
                        } else if(!have_best){
                            if(geometry_ok==0)++auto_no_geometry;
                            else ++auto_no_budget_cut;
                            std::cerr << "PR3D4D5D_AUTO\tphase=SKIP"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tgeometry_ok=" << geometry_ok
                                      << "\tbudget_ok=" << budget_ok
                                      << "\tdecision=" << (geometry_ok==0
                                          ? "NO_GEOMETRY" : "NO_BUDGET_CUT") << '\n';
                        } else if(auto_attempted<auto_max_attempts){
                            publish_here=true;
                            ++auto_attempted;
                            if(primary_auto_candidate){
                                ++primary_attempted;
                                std::cerr << "PR3D4D5D_PRIMARY_AUTO\tphase=SELECT"
                                          << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                          << "\testimated_cells=" << estimate.pair_cells
                                          << "\tdecision=TRY_STAGED_JOIN\n";
                            }
                            seen_targets.insert(block_target);
                            std::cerr << "PR3D4D5D_AUTO\tphase=SELECT"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\testimated_cells=" << estimate.pair_cells
                                      << "\tdecision=TRY_STAGED_JOIN\n";
                        } else {
                            ++auto_skipped_limit;
                            if(primary_auto_candidate)++primary_skipped_limit;
                            std::cerr << "PR3D4D5D_AUTO\tphase=SKIP"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tgeometry_ok=" << geometry_ok
                                      << "\tbudget_ok=" << budget_ok
                                      << "\tdecision=ATTEMPT_LIMIT\n";
                        }
                    }
                    std::cerr << "PR3D4D5D_SEARCH_AUDIT\tphase=SUMMARY"
                              << "\twindow=" << win_idx << "\tblock=" << (b+1)
                              << "\tcandidates=" << positions.size()
                              << "\tgeometry_ok=" << geometry_ok
                              << "\tbudget_ok=" << budget_ok
                              << "\tdecision=" << (have_best?"GEOMETRY_CANDIDATE_ONLY":"REFUSED")
                              << "\treason=" << (have_best?"NONE":(search_refusal=="NONE"?"NO_JOINT_CUT":search_refusal))
                              << '\n';
                    if(have_best) {
                        std::cerr << "PR3D4D5D_SEARCH_AUDIT\tphase=BEST"
                                  << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                  << "\tref_cut_local=" << best_cut
                                  << "\tref_cut_global=" << (w.from+best_cut)
                                  << "\tleft_cells=" << best_left
                                  << "\tright_cells=" << best_right
                                  << "\tbracket_sum=" << best_bracket << '\n';
                        for(std::size_t k=0;k<search_lanes.size();++k) {
                            const auto& lane=search_lanes[k];
                            std::cerr << "PR3D4D5D_SEARCH_AUDIT\tphase=ROW"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tread_id=" << dna[lane.chosen_index].id
                                      << "\tquery_cut_local=" << best_queries[k]
                                      << "\tquery_cut_global=" <<
                                         (static_cast<std::int64_t>(global_begin[lane.local_index])+best_queries[k])
                                      << '\n';
                        }
                        // 5D2D shadow retains its original read-only behavior.
                        // 5D2E prepares a joined MSA but does not touch Stage here.
                        // Neither is proof of correct positional orthology.
                        const char* shadow_env=std::getenv("HALIGN4_5D2D_SHADOW");
                        const char* shadow_target=std::getenv("HALIGN4_5D2D_TARGET");
                        const bool shadow_here=shadow_env && std::string(shadow_env)=="1" &&
                           shadow_target && std::string(shadow_target)==
                               (std::to_string(win_idx)+":"+std::to_string(b+1));
                        if(shadow_here || publish_here) {
                            const char* trace=publish_here ? "PR3D4D5D_PUBLISH" : "PR3D4D5D_SHADOW";
                            std::string shadow_reason="NONE";
                            bool left_ok=false,right_ok=false,joined_ok=false;
                            std::uint64_t shadow_left_cells=0,shadow_right_cells=0;
                            std::size_t shadow_left_columns=0,shadow_right_columns=0;
                            std::int64_t left_ms=-1,right_ms=-1;
                            std::vector<std::size_t> cut_offsets(dna.size(),0);
                            if(search_lanes.size()+1!=dna.size() ||
                               best_queries.size()!=search_lanes.size() ||
                               chosen.size()!=dna.size() ||
                               best_cut<=block.from || best_cut>=block.to ||
                               dna.empty() ||
                               dna[0].bases.size()!=block.to-block.from) {
                                shadow_reason="INCONSISTENT_PLANNER_ROWS";
                            } else {
                                cut_offsets[0]=best_cut-block.from;
                                for(std::size_t k=0;k<search_lanes.size();++k) {
                                    const auto& lane=search_lanes[k];
                                    if(lane.chosen_index!=k+1 ||
                                       best_queries[k]<=lane.query_begin ||
                                       best_queries[k]>=lane.query_end) {
                                        shadow_reason="INVALID_QUERY_CUT";break;
                                    }
                                    const auto off=best_queries[k]-lane.query_begin;
                                    if(off<=0 ||
                                       off>=static_cast<std::int64_t>(dna[k+1].bases.size())) {
                                        shadow_reason="INVALID_QUERY_OFFSET";break;
                                    }
                                    cut_offsets[k+1]=static_cast<std::size_t>(off);
                                }
                            }
                            std::vector<native_msa::Sequence> shadow_left,shadow_right;
                            if(shadow_reason=="NONE") {
                                shadow_left.reserve(dna.size());
                                shadow_right.reserve(dna.size());
                                for(std::size_t j=0;j<dna.size();++j) {
                                    const auto cut=cut_offsets[j];
                                    if(cut<1024 || dna[j].bases.size()-cut<1024) {
                                        shadow_reason="SHORT_SEGMENT";break;
                                    }
                                    shadow_left.push_back({dna[j].id,dna[j].bases.substr(0,cut)});
                                    shadow_right.push_back({dna[j].id,dna[j].bases.substr(cut)});
                                }
                            }
                            if(shadow_reason=="NONE") {
                                const auto el=local_work_budget::estimate(shadow_left);
                                const auto er=local_work_budget::estimate(shadow_right);
                                shadow_left_cells=el.pair_cells;
                                shadow_right_cells=er.pair_cells;
                                if(!local_work_budget::permitted(el,cfg.max_rescue_work_cells) ||
                                   !local_work_budget::permitted(er,cfg.max_rescue_work_cells)) {
                                    shadow_reason="SEGMENT_WORK_CAP";
                                } else if(el.pair_cells!=best_left || er.pair_cells!=best_right) {
                                    shadow_reason="ESTIMATE_DISAGREES_WITH_SEARCH";
                                }
                            }
                            if(shadow_reason=="NONE") {
                                const auto shadow_valid=[&](
                                    const native_msa::Alignment& msa,
                                    const std::vector<native_msa::Sequence>& source_rows) -> bool {
                                    if(!plausible(msa,source_rows,cfg.min_reference_identity))return false;
                                    if(msa.rows.size()!=source_rows.size())return false;
                                    for(std::size_t j=0;j<source_rows.size();++j) {
                                        std::string reconstructed;
                                        reconstructed.reserve(source_rows[j].bases.size());
                                        for(char c:msa.rows[j].bases)if(c!='-')reconstructed.push_back(c);
                                        if(reconstructed!=source_rows[j].bases)return false;
                                    }
                                    return true;
                                };
                                try {
                                    std::vector<std::string> concatenated(dna.size());
                                    const auto t0=std::chrono::steady_clock::now();
                                    {
                                        const auto aligned_left=native_msa::align(shadow_left,options);
                                        shadow_left_columns=aligned_left.columns;
                                        left_ok=shadow_valid(aligned_left,shadow_left);
                                        if(left_ok)for(std::size_t j=0;j<dna.size();++j)
                                            concatenated[j]=aligned_left.rows[j].bases;
                                    }
                                    const auto t1=std::chrono::steady_clock::now();
                                    left_ms=std::chrono::duration_cast<std::chrono::milliseconds>(t1-t0).count();
                                    {
                                        const auto aligned_right=native_msa::align(shadow_right,options);
                                        shadow_right_columns=aligned_right.columns;
                                        right_ok=shadow_valid(aligned_right,shadow_right);
                                        if(right_ok)for(std::size_t j=0;j<dna.size();++j)
                                            concatenated[j]+=aligned_right.rows[j].bases;
                                    }
                                    const auto t2=std::chrono::steady_clock::now();
                                    right_ms=std::chrono::duration_cast<std::chrono::milliseconds>(t2-t1).count();
                                    if(left_ok && right_ok &&
                                       shadow_left_columns<=100000 &&
                                       shadow_right_columns<=100000-shadow_left_columns) {
                                        native_msa::Alignment stitched;
                                        stitched.columns=shadow_left_columns+shadow_right_columns;
                                        for(std::size_t j=0;j<dna.size();++j)
                                            stitched.rows.push_back({dna[j].id,std::move(concatenated[j])});
                                        joined_ok=shadow_valid(stitched,dna);
                                        if(joined_ok && publish_here){
                                            // Full preflight BEFORE any Stage privateRegion/write.
                                            bool ready=begins.size()==dna.size() &&
                                                ends.size()==dna.size() &&
                                                rescued.size()==dna.size() &&
                                                chosen.size()==dna.size() &&
                                                begins[0]==ref0 && ends[0]==ref1 &&
                                                stage.cursor(0)==ref0;
                                            for(std::size_t j=0;ready && j<dna.size();++j){
                                                if(chosen[j]>=fasta.reads().size() ||
                                                   begins[j]<stage.cursor(chosen[j]) ||
                                                   ends[j]<begins[j] ||
                                                   ends[j]>fasta.reads()[chosen[j]].bases ||
                                                   ends[j]-begins[j]!=dna[j].bases.size() ||
                                                   dna[j].id!=fasta.reads()[chosen[j]].id)
                                                    ready=false;
                                                for(std::size_t k=0;ready && k<j;++k)
                                                    if(chosen[k]==chosen[j])ready=false;
                                            }
                                            if(ready)prepared_join=std::move(stitched);
                                            else {joined_ok=false;shadow_reason="STAGE_PREFLIGHT_INVALID";}
                                        }
                                    }
                                    if(!left_ok)shadow_reason="LEFT_INVALID_OR_IMPLAUSIBLE";
                                    else if(!right_ok)shadow_reason="RIGHT_INVALID_OR_IMPLAUSIBLE";
                                    else if(!joined_ok && shadow_reason=="NONE")
                                        shadow_reason="JOIN_INVALID_OR_IMPLAUSIBLE";
                                } catch(const std::exception& e) {
                                    // Diagnostic error only. Normal 5C path still runs.
                                    shadow_reason="NATIVE_EXCEPTION";
                                    std::cerr << trace << "\tphase=EXCEPTION"
                                              << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                              << "\twhat=" << e.what() << '\n';
                                }
                            }
                            std::cerr << trace << "\tphase=RESULT"
                                      << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                      << "\tleft_cells=" << shadow_left_cells
                                      << "\tright_cells=" << shadow_right_cells
                                      << "\tleft_columns=" << shadow_left_columns
                                      << "\tright_columns=" << shadow_right_columns
                                      << "\tleft_ms=" << left_ms << "\tright_ms=" << right_ms
                                      << "\tleft_valid=" << (left_ok?1:0)
                                      << "\tright_valid=" << (right_ok?1:0)
                                      << "\tjoin_valid=" << (joined_ok?1:0)
                                      << "\tdecision=" << (publish_here
                                          ? (prepared_join?"PREPARED":"FALLBACK_5C")
                                          : (joined_ok?"SHADOW_STRUCTURAL_PASS":"SHADOW_REFUSED"))
                                      << "\treason=" << shadow_reason << '\n';
                        }
                    } else if(publish_here) {
                        std::cerr << "PR3D4D5D_PUBLISH\tphase=RESULT"
                                  << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                  << "\tdecision=FALLBACK_5C\treason=NO_JOINT_CUT\n";
                    }
                }
                // Successful 5D2E path replaces only this over-budget call.
                // Prealigned halves were fully checked and concatenated first.
                // The existing Stage accepted() performs a SECOND lossless check.
                // On spool I/O failure processing aborts: Stage's private spool is
                // destroyed and Stage::publish() is never called.
                if(prepared_join){
                    stats.work_cap_max_estimated_cells=std::max(
                        stats.work_cap_max_estimated_cells,estimate.pair_cells);
                    for(std::size_t i=1;i<chosen.size();++i)
                        stage.privateRegion(chosen[i],begins[i],win_idx,b+1,
                                            "QUERY_PREFIX_UNRESOLVED");
                    stage.accepted(win_idx,b+1,chosen,begins,ends,*prepared_join,
                                   ref0,ref1,rescued);
                    for(const auto r:mb_rows)
                        if(std::find(chosen.begin(),chosen.end(),r)!=chosen.end())++mb_accepted;
                    for(const auto r:mw_rows)
                        if(std::find(chosen.begin(),chosen.end(),r)!=chosen.end())++mw_accepted;
                    if(virtual_macro_plan)
                        virtual_macro_plan->observe(static_cast<std::size_t>(win_idx-1),
                            chosen,begins,ends,ref0,ref1);
                    for(bool x:rescued)if(x)++stats.rescued_local_rows;
                    ++stats.aligned_blocks;
                    stats.aligned_reference_bases+=ref1-ref0;
                    committed_targets.insert(block_target);
                    if(primary_auto_candidate){
                        ++primary_committed;
                        std::cerr << "PR3D4D5D_PRIMARY_AUTO\tphase=COMMITTED"
                                  << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                  << "\tcolumns=" << prepared_join->columns
                                  << "\tdecision=JOIN_ACCEPTED_STAGED\n";
                    }
                    if(triple_prepared){
                        if(triple_auto_selected)++triple_auto_committed;
                        if(triple_publish_here)triple_target_committed=true;
                        std::cerr << "PR3D4D5D_TRIPLE_PUBLISH\tphase=COMMITTED"
                                  << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                  << "\tcolumns=" << prepared_join->columns
                                  << "\tdecision=JOIN_ACCEPTED_STAGED\n";
                    } else {
                        std::cerr << "PR3D4D5D_PUBLISH\tphase=COMMITTED"
                                  << "\twindow=" << win_idx << "\tblock=" << (b+1)
                                  << "\tcolumns=" << prepared_join->columns
                                  << "\tdecision=JOIN_ACCEPTED_STAGED\n";
                    }
                    continue;
                }
                stats.work_cap_max_estimated_cells=std::max(
                    stats.work_cap_max_estimated_cells,estimate.pair_cells);
                bool changed=false;
                if (!local_work_budget::permitted(estimate,cfg.max_rescue_work_cells)) {
                    std::cerr << "PR3D4D5D_TRACE\tphase=BEFORE"
                              << "\twindow=" << win_idx
                              << "\tblock=" << (b+1)
                              << "\tcap=" << cfg.max_rescue_work_cells
                              << "\trows=" << estimate.rows
                              << "\tbases=" << estimate.bases
                              << "\tmax_row=" << estimate.max_row
                              << "\tcells=" << estimate.pair_cells << '\n';
                }
                while (!local_work_budget::permitted(estimate,cfg.max_rescue_work_cells)) {
                    std::size_t drop=rescued.size();
                    for (std::size_t j=rescued.size();j>1;--j)
                        if (rescued[j-1]) {drop=j-1;break;}
                    if (drop==rescued.size())break;
                    const auto dropped_read_index=chosen[drop];
                    const auto dropped_bases=dna[drop].bases.size();
                    const auto cells_before_drop=estimate.pair_cells;
                    chosen.erase(chosen.begin()+drop);
                    begins.erase(begins.begin()+drop);
                    ends.erase(ends.begin()+drop);
                    dna.erase(dna.begin()+drop);
                    rescued.erase(rescued.begin()+drop);
                    ++stats.work_cap_dropped_rescue_rows;
                    changed=true;
                    estimate=local_work_budget::estimate(dna);
                    std::cerr << "PR3D4D5D_TRACE\tphase=DROP"
                              << "\twindow=" << win_idx
                              << "\tblock=" << (b+1)
                              << "\tread_index=" << dropped_read_index
                              << "\tdropped_bases=" << dropped_bases
                              << "\tcells_before=" << cells_before_drop
                              << "\tcells_after=" << estimate.pair_cells
                              << "\trows_after=" << estimate.rows << '\n';
                }
                if (changed) {
                    std::cerr << "PR3D4D5C_WORK_CAP\twindow=" << win_idx
                              << "\tblock=" << (b+1)
                              << "\tdropped_rescue=" << stats.work_cap_dropped_rescue_rows
                              << "\testimated_cells=" << estimate.pair_cells << '\n';
                }
                if (chosen.size()<2 || !local_work_budget::permitted(estimate,cfg.max_rescue_work_cells)) {
                    ++stats.work_cap_skipped_blocks;
                    std::cerr << "PR3D4D5C_WORK_CAP\twindow=" << win_idx
                              << "\tblock=" << (b+1) << "\tdecision=PRIVATE"
                              << "\testimated_cells=" << estimate.pair_cells << '\n';
                    stage.privateRegion(0,ref1,win_idx,b+1,"LOCAL_NO_SAFE_CANDIDATE");
                    continue;
                }
            }
            auto aligned=native_msa::align(dna,options);
            if(!plausible(aligned,dna,cfg.min_reference_identity)){
                // A rescued query must never veto an already supported
                // primary alignment: retry the primary-only read set.
                if(std::any_of(rescued.begin(),rescued.end(),[](bool x){return x;})){
                    std::vector<std::size_t> base_chosen;
                    std::vector<Pos> base_begins,base_ends;
                    std::vector<native_msa::Sequence> base_dna;
                    for(std::size_t j=0;j<chosen.size();++j){
                        if(rescued[j])continue;
                        base_chosen.push_back(chosen[j]);
                        base_begins.push_back(begins[j]);
                        base_ends.push_back(ends[j]);
                        base_dna.push_back(dna[j]);
                    }
                    if(base_dna.size()>=2){
                        auto base_aligned=native_msa::align(base_dna,options);
                        if(plausible(base_aligned,base_dna,cfg.min_reference_identity)){
                            chosen=std::move(base_chosen);
                            begins=std::move(base_begins);
                            ends=std::move(base_ends);
                            dna=std::move(base_dna);
                            rescued.assign(chosen.size(),false);
                            aligned=std::move(base_aligned);
                        }
                    }
                }
            }
            // HALIGN4_5D4R_POSTCHECK: if native local MSA fails plausible()
            // on coverage, permit an independently verified ungapped candidate
            // only for 2 sequences. Native plausible() + Stage checks still apply.
            if(d4r_enabled && dna.size()==2 &&
               begins[0]==begins[1] && dna[0].bases.size()==dna[1].bases.size() &&
               !plausible(aligned,dna,cfg.min_reference_identity)){
                const auto it=std::find(index.begin(),index.end(),chosen[1]);
                if(it!=index.end()){
                    const auto li=static_cast<std::size_t>(it-index.begin());
                    if(li>0 && begins[0]>=w.from && begins[1]>=global_begin[li]){
                        const auto ro=static_cast<std::size_t>(begins[0]-w.from);
                        const auto qo=static_cast<std::size_t>(begins[1]-global_begin[li]);
                        if(high_identity_local::supported(dna[0].bases,dna[1].bases,
                           local[0].bases,local[li].bases,ro,qo)){
                            native_msa::Alignment direct;
                            direct.rows=dna;
                            direct.columns=dna[0].bases.size();
                            if(plausible(direct,dna,cfg.min_reference_identity)){
                                aligned=std::move(direct);
                                std::cerr<<"HALIGN4_5D4R\tphase=DIRECT_VALIDATED"
                                         <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                                         <<"\tfrom="<<ref0<<"\tto="<<ref1<<'\n';
                            }
                        }
                    }
                }
            }
            // Stage3: compare the original local abPOA result against a
            // strictly gated *ungapped* candidate. The context is virtual;
            // this does not reassign any original DNA base or raise budgets.
            // Evaluate at most two candidate geometries (existing projection,
            // and same-index when allowed), only for TWO sequences.
            if(s3_enabled && chosen.size()==2 && index.size()==2 &&
               chosen[0]==0 && chosen[1]==index[1] &&
               ref1>ref0 && ref1-ref0<=cfg.local_max_bases){
                const bool failed_before=!plausible(aligned,dna,cfg.min_reference_identity);
                const auto ref_local=block.from;
                const auto n=static_cast<std::size_t>(ref1-ref0);
                const auto qread=chosen[1];
                std::optional<stage3_local::DirectAlternative> best;
                Pos best_from=0;
                // Existing projection, including an offset supported by
                // real accepted macrocontext blocks.
                if(begins[1]>=global_begin[1] && ends[1]>=begins[1] &&
                   ends[1]-begins[1]==n){
                    const auto qloc=begins[1]-global_begin[1];
                    best=stage3_local::guarded_direct(aligned,
                        local[0].bases,local[1].bases,ref_local,qloc,
                        local[0].id,local[1].id,n,cfg.local_max_bases);
                    if(best)best_from=begins[1];
                }
                // Alternative equal original-coordinate hypothesis; only
                // tested if still at/after the query cursor, inside the
                // previously loaded window and independently seed-supported.
                if(ref0>=global_begin[1] && ref0>=stage.cursor(qread)){
                    const auto qloc=ref0-global_begin[1];
                    auto candidate=stage3_local::guarded_direct(aligned,
                        local[0].bases,local[1].bases,ref_local,qloc,
                        local[0].id,local[1].id,n,cfg.local_max_bases);
                    if(candidate && (!best || candidate->proposal_sp<best->proposal_sp)){
                        best=std::move(candidate);best_from=ref0;
                    }
                }
                if(best){
                    // Keep the native minimum identity and stage validators.
                    const std::vector<native_msa::Sequence> trial=best->msa.rows;
                    if(plausible(best->msa,trial,cfg.min_reference_identity)){
                        std::cerr<<"HALIGN4_STAGE3_LOCAL"
                                 <<"\tphase=DIRECT_VERIFIED\twindow="<<win_idx
                                 <<"\tblock="<<(b+1)
                                 <<"\tref_from="<<ref0<<"\tref_to="<<ref1
                                 <<"\tquery_from="<<best_from
                                 <<"\twitnesses="<<best->witnesses
                                 <<"\told_sp="<<best->baseline_sp
                                 <<"\tnew_sp="<<best->proposal_sp
                                 <<"\told_paired="<<best->baseline_paired
                                 <<"\tnew_paired="<<best->proposal_paired<<'\n';
                        aligned=std::move(best->msa);
                        if(begins[1]!=best_from){rescued[1]=true;}
                        begins[1]=best_from;
                        ends[1]=best_from+n;
                        dna[1]=trial[1];
                        ++s3_direct;
                        if(failed_before)++s3_postcheck_saved;
                    }
                }
            }

            if(!plausible(aligned,dna,cfg.min_reference_identity)){
                if(d4q_enabled && d4e_enabled){
                    for(std::size_t j=1;j<dna.size();++j){
                        std::uint64_t paired=0,identity=0;
                        for(std::size_t col=0;col<aligned.columns;++col){
                            const auto refchar=aligned.rows[0].bases[col];
                            const auto qchar=aligned.rows[j].bases[col];
                            if(refchar!='-' && qchar!='-'){
                                ++paired;
                                if(refchar==qchar && refchar!='N')++identity;
                            }
                        }
                        const std::uint64_t shortest=std::min(
                            dna[0].bases.size(),dna[j].bases.size());
                        const bool coverage_ok=shortest>0 && paired*100>=shortest*65;
                        const bool identity_ok=paired>0 &&
                            static_cast<double>(identity)/paired>=cfg.min_reference_identity;
                        std::cerr<<"HALIGN4_5D4Q\tphase=POSTCHECK"
                                 <<"\tread="<<dna[j].id
                                 <<"\twindow="<<win_idx<<"\tblock="<<(b+1)
                                 <<"\tref_from="<<ref0<<"\tref_to="<<ref1
                                 <<"\tq_from="<<begins[j]<<"\tq_to="<<ends[j]
                                 <<"\tpaired="<<paired<<"\tidentical="<<identity
                                 <<"\tmin_length="<<shortest
                                 <<"\tcoverage_ok="<<(coverage_ok?1:0)
                                 <<"\tidentity_ok="<<(identity_ok?1:0)<<'\n';
                    }
                }
                ++stats.rejected_postcheck;
                stage.privateRegion(0,ref1,win_idx,b+1,"POSTCHECK_REJECTED");continue;
            }
            // Private query intervals BEFORE the accepted block, never promoted as homology.
            for(std::size_t i=1;i<chosen.size();++i)
                stage.privateRegion(chosen[i],begins[i],win_idx,b+1,"QUERY_PREFIX_UNRESOLVED");
            stage.accepted(win_idx,b+1,chosen,begins,ends,aligned,ref0,ref1,rescued);
            for(const auto r:mb_rows)
                if(std::find(chosen.begin(),chosen.end(),r)!=chosen.end())++mb_accepted;
            for(const auto r:mw_rows)
                if(std::find(chosen.begin(),chosen.end(),r)!=chosen.end())++mw_accepted;
            if(virtual_macro_plan)
                virtual_macro_plan->observe(static_cast<std::size_t>(win_idx-1),
                    chosen,begins,ends,ref0,ref1);
            for(bool x:rescued)if(x)++stats.rescued_local_rows;
            ++stats.aligned_blocks;stats.aligned_reference_bases+=ref1-ref0;
        }
    }
    for(std::size_t r=0;r<fasta.reads().size();++r)
        stage.privateRegion(r,fasta.reads()[r].bases,win_idx+1,0,"READ_TAIL_UNRESOLVED");
    if(primary_auto_requested){
        std::cerr << "PR3D4D5D_PRIMARY_AUTO\tphase=SUMMARY"
                  << "\teligible=" << primary_eligible
                  << "\tfeasible=" << primary_feasible
                  << "\tblocked=" << primary_blocked
                  << "\tattempted=" << primary_attempted
                  << "\tcommitted=" << primary_committed
                  << "\tfallback=" << (primary_attempted-primary_committed)
                  << "\tskipped_limit=" << primary_skipped_limit
                  << "\tdecision=STAGED_FOR_PUBLISH\n";
    }
    if(auto_triple_requested){
        std::cerr << "PR3D4D5D_TRIPLE_AUTO\tphase=SUMMARY"
                  << "\teligible=" << triple_auto_eligible
                  << "\tfeasible=" << triple_auto_feasible
                  << "\tattempted=" << triple_auto_attempted
                  << "\tcommitted=" << triple_auto_committed
                  << "\tno_budget_pair=" << triple_auto_no_cut
                  << "\tskipped_limit=" << triple_auto_skipped_limit
                  << "\tfallback=" << (triple_auto_attempted-triple_auto_committed)
                  << "\tdecision=STAGED_FOR_PUBLISH\n";
    }
    if(triple_publish_requested){
        if(!triple_target_seen)
            throw std::runtime_error("5D2K target block not encountered: "+triple_publish_target);
        std::cerr << "PR3D4D5D_TRIPLE_PUBLISH\tphase=SUMMARY"
                  << "\ttarget=" << triple_publish_target
                  << "\tcommitted=" << (triple_target_committed?1:0)
                  << "\tdecision=STAGED_FOR_PUBLISH\n";
    }
    if(publish_requested){
        if(auto_requested) {
            std::cerr << "PR3D4D5D_AUTO\tphase=SUMMARY"
                      << "\teligible=" << auto_eligible
                      << "\tgeometry_blocked=" << auto_no_geometry
                      << "\tbudget_blocked=" << auto_no_budget_cut
                      << "\tfeasible=" << (auto_eligible-auto_no_geometry-auto_no_budget_cut)
                      << "\tmax_attempts=" << auto_max_attempts
                      << "\tattempted=" << auto_attempted
                      << "\tcommitted=" << committed_targets.size()
                      << "\tfallback=" << (auto_attempted-committed_targets.size())
                      << "\tskipped_limit=" << auto_skipped_limit
                      << "\tdecision=STAGED_FOR_PUBLISH\n";
        } else {
            for(const auto& requested:publish_targets)
                if(!seen_targets.count(requested))
                    throw std::runtime_error("5D2F target block not encountered: "+requested);
            if(multiple_requested)
                std::cerr << "PR3D4D5D_MULTI\tphase=SUMMARY"
                          << "\trequested=" << publish_targets.size()
                          << "\tseen=" << seen_targets.size()
                          << "\tcommitted=" << committed_targets.size()
                          << "\tfallback=" << (publish_targets.size()-committed_targets.size())
                          << "\tdecision=STAGED_FOR_PUBLISH\n";
        }
    }
    stats.private_bases=stage.privateBases();stats.output_columns=stage.columns();
    stage.publish();
    if(mw_enabled)
        std::cerr<<"HALIGN4_MULTIWAY_LOCAL"
                 <<"\tchecked="<<mw_checked
                 <<"\tproposed="<<mw_proposed
                 <<"\taccepted="<<mw_accepted
                 <<"\trejected="<<mw_rejected
                 <<"\tvirtual_splits="<<mw_virtual_splits
                 <<"\tshort_parts="<<mw_short_parts
                 <<"\treplaced_unsuitable="<<mw_replaced_unsuitable
                 <<"\tstatus=EXPERIMENTAL_NOT_ANCESTRAL_TRUTH"<<'\n';
    if(s3_enabled)
        std::cerr<<"HALIGN4_STAGE3_LOCAL"
                 <<"\tsplits="<<s3_splits
                 <<"\tlogical_parts="<<s3_logical_parts
                 <<"\tdirect_verified="<<s3_direct
                 <<"\tpostcheck_saved="<<s3_postcheck_saved
                 <<"\tstatus=OPT_IN_EXPERIMENTAL_NOT_BIOLOGICAL_TRUTH"<<'\n';
    if(mb_enabled)
        std::cerr<<"HALIGN4_MACRO_BLOCK_FEEDBACK"
                 <<"\tchecked="<<mb_checked
                 <<"\tno_accepted_support="<<mb_no_support
                 <<"\trejected_gate_or_bounds="<<mb_rejected
                 <<"\tproposed="<<mb_proposed
                 <<"\taccepted="<<mb_accepted
                 <<"\tstatus=EXPERIMENTAL_NOT_HOMOLOGY_TRUTH"<<'\n';
    if(vf_enabled)
        std::cerr<<"HALIGN4_MACRO_FEEDBACK"
                 <<"\tproposed="<<vf_proposed
                 <<"\trejected="<<vf_rejected
                 <<"\tno_accepted_history="<<vf_no_prior
                 <<"\tstatus=OPT_IN_RECRUITMENT_NOT_VERIFIED"<<'\n';
    if(virtual_macro_plan){
        virtual_macro_plan->write(vm_destination);
        const auto revised=virtual_macro_plan->revised_views();
        std::size_t changed=0;
        const auto& online=virtual_macro_plan->online_views();
        for(std::size_t i=0;i<online.size();++i)
            if(virtual_macrocontexts::Planner::changed(online[i],revised[i]))++changed;
        std::cerr<<"HALIGN4_VIRTUAL_MACROS\tviews="<<online.size()
                 <<"\trevised="<<changed
                 <<"\tpath="<<vm_destination
                 <<"\tstatus=HYPOTHESIS_ONLY_NO_MSA_EDITS"<<'\n';
    }
    if(macro_plan){
        // Candidate-only coordinate metadata. No addition to Stage::accepted,
        // homology rescue, local MSA, or global reconstruction.
        macrosegments::write(*macro_plan,macro_reads,macro_destination);
        std::cerr<<"HALIGN4_MACROSEGMENTS"
                 <<"\tpath="<<macro_destination
                 <<"\tstatus=CANDIDATE_ONLY_NOT_VERIFIED"<<'\n';
    }
    if(sp_enabled){
        std::vector<fs::path> sp_rows;
        std::vector<std::string> sp_ids;
        std::vector<std::uint64_t> sp_original_lengths;
        for(std::size_t r=0;r<fasta.reads().size();++r){
            sp_rows.push_back(stage.dir()/("read_"+std::to_string(r)+".raw"));
            sp_ids.push_back(fasta.reads()[r].id);
            sp_original_lengths.push_back(fasta.reads()[r].bases);
        }
        const auto scored=sp_quality::score_raw_rows(
            sp_rows,sp_ids,sp_original_lengths,stage.columns());
        sp_quality::write_json(sp_destination,scored);
        std::cerr << "HALIGN4_SP_REPORT"
                  << "\tsp_avg=" << scored.average()
                  << "\tsp_normalized=" << scored.normalized()
                  << "\tpaired=" << scored.paired
                  << "\tpath=" << sp_destination << std::endl;
    }
    return stats;
}
} // namespace ultralong
