#include <cstdlib>
#include "ultralong/window64_msa.hpp"
#include "ultralong/conservative_profile_refine.hpp"
#include "ultralong/global_star_realign.hpp"
#include "ultralong/v36_rc0_rethread.hpp"
#include "profile_dag_merge.hpp"
#include "v33l_unique_anchor.hpp"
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
#include <unordered_map>
#include <map>
#include <tuple>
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
    Stage(const fs::path& output,const fs::path& report,const SparseFasta& fasta,
          double native_min_identity=0.85):out_(output),report_(report),fasta_(fasta),cursor_(fasta.reads().size()),
          v33_min_identity_(native_min_identity) {
        if(out_==report_ || out_==fasta.path()||report_==fasta.path()||out_.parent_path()!=report_.parent_path()||
           fs::exists(out_)||fs::exists(report_)||!fs::is_directory(out_.parent_path()))
            throw std::invalid_argument("input, output, report must be distinct new files in a shared directory");
        // Reject invalid instrumentation settings and output collisions BEFORE
        // allocating the private staging directory (constructor exception safe).
        if(std::getenv("HALIGN4_V33L_ANCHOR_BATCH")){
            auto new_sidecar=out_;
            new_sidecar += ".v33lanchor.tsv";
            if(fs::exists(new_sidecar))
                throw std::invalid_argument("v3.3L anchor report destination already exists");
        }
        const char* shadow_raw=std::getenv("HALIGN4_V3_SHADOW_LEDGER");
        if(shadow_raw){
            if(std::string(shadow_raw)!="1")
                throw std::invalid_argument("HALIGN4_V3_SHADOW_LEDGER accepts only 1");
            shadow_dest_=out_;
            shadow_dest_ += ".v3shadow.tsv";
            if(fs::exists(shadow_dest_))
                throw std::invalid_argument("v3 shadow ledger destination already exists");
        }
        const char* deferred_raw=std::getenv("HALIGN4_V31_DEFERRED_ASSEMBLY");
        if(deferred_raw){
            if(std::string(deferred_raw)!="1")
                throw std::invalid_argument("HALIGN4_V31_DEFERRED_ASSEMBLY accepts only 1");
            deferred_mode_=true;
        }
        const char* v32_raw=std::getenv("HALIGN4_V32_PRIVATE_BRIDGES");
        if(v32_raw){
            if(std::string(v32_raw)!="1")
                throw std::invalid_argument("HALIGN4_V32_PRIVATE_BRIDGES accepts only 1");
            if(!deferred_mode_)
                throw std::invalid_argument("HALIGN4_V32_PRIVATE_BRIDGES requires deferred assembly");
            v32_dest_=out_;
            v32_dest_ += ".v32proposals.tsv";
            if(fs::exists(v32_dest_))
                throw std::invalid_argument("v3.2 proposal output already exists");
        }
        const char* v33_raw=std::getenv("HALIGN4_V33_LOCAL_GATE");
        if(v33_raw){
            if(std::string(v33_raw)!="1")
                throw std::invalid_argument("HALIGN4_V33_LOCAL_GATE accepts only 1");
            if(v32_dest_.empty() || !deferred_mode_ ||
               !(v33_min_identity_>=0.5 && v33_min_identity_<=1.0))
                throw std::invalid_argument("v3.3 local gate requires v3.2, deferred replay and a valid identity threshold");
            v33_dest_=out_;
            v33_dest_ += ".v33local.tsv";
            if(fs::exists(v33_dest_))
                throw std::invalid_argument("v3.3 local gate output already exists");
        }
        const char* v33b_raw=std::getenv("HALIGN4_V33B_INTERIOR_GATE");
        if(v33b_raw){
            if(std::string(v33b_raw)!="1")
                throw std::invalid_argument("HALIGN4_V33B_INTERIOR_GATE accepts only 1");
            if(v33_dest_.empty() || v32_dest_.empty() || !deferred_mode_)
                throw std::invalid_argument("v3.3b interior gate requires v3.3a, v3.2 and deferred replay");
            v33b_dest_=out_;
            v33b_dest_ += ".v33binterior.tsv";
            if(fs::exists(v33b_dest_))
                throw std::invalid_argument("v3.3b interior report already exists");
        }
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
        const char* v33c_raw=std::getenv("HALIGN4_V33C_NATIVE_RECONCILE");
        if(v33c_raw){
            if(std::string(v33c_raw)!="1")
                throw std::invalid_argument("HALIGN4_V33C_NATIVE_RECONCILE accepts only 1");
            if(v33b_dest_.empty() || v33_dest_.empty() || v32_dest_.empty() || !deferred_mode_)
                throw std::invalid_argument("v3.3c requires all v3.3b evidence and deferred assembly");
            v33c_dest_=out_;
            v33c_dest_ += ".v33creconcile.tsv";
            if(fs::exists(v33c_dest_))
                throw std::invalid_argument("v3.3c report already exists");
        }
        if(deferred_mode_){
            deferred_payload_.open(dir_/"deferred_alignment_rows.bin",std::ios::binary|std::ios::trunc);
            if(!deferred_payload_)throw std::runtime_error("cannot open deferred MSA payload spool");
        }
        journal_<<"status\twindow\tblock\tread_id\tquery_start\tquery_end\tref_start\tref_end\tcolumns\tnote\n";
        // v3.0/v3.1: separate, opt-in, read-only decision representation.
        // Legacy spools, cursors, block report and MSA remain authoritative.
        if(!shadow_dest_.empty()){
            shadow_.open(dir_/"provisional.tsv",std::ios::binary|std::ios::trunc);
            if(!shadow_)throw std::runtime_error("cannot open v3 shadow ledger staging file");
            shadow_enabled_=true;
            shadow_cursor_.assign(cursor_.size(),0);
            shadow_<<"# HALIGN4_V3_SHADOW_V1 PRE_DUPLICATE_SYNC, NO_REASSEMBLY, NO_MSA_EDITS\n";
            shadow_<<"event\twindow\tblock\taction\tread_id\tread_index\trow_kind\tquery_start\tquery_end\tcolumn_start\tcolumn_end\tnote\n";
            if(!shadow_)throw std::runtime_error("cannot write v3 shadow ledger header");
        }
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
        if(deferred_mode_ && to!=begin){
            // Logical operation first; original DNA is read only on final replay.
            DeferredEvent ev;
            ev.is_private=true;
            ev.window=window;
            ev.block=block;
            ev.column_begin=width_;
            ev.columns=to-begin;
            ev.rows.push_back(DeferredRow{r,begin,to,0});
            deferred_events_.push_back(std::move(ev));
            width_+=to-begin;
            private_bases_+=to-begin;
        }else if(!deferred_mode_){
            Pos pos=begin;
            while(pos<to){
                const auto n=std::min(CHUNK,to-pos);
                auto bases=fasta_.slice(r,pos,n,CHUNK);
                for(std::size_t j=0;j<cursor_.size();++j){
                    if(j==r)write(j,bases);else gaps(j,n);
                }
                width_+=n;private_bases_+=n;pos+=n;
            }
        }
        if(to!=begin) journal_<<"PRIVATE\t"<<window<<'\t'<<block<<'\t'<<fasta_.reads()[r].id<<'\t'<<begin<<'\t'<<to
                              <<"\tNA\tNA\t"<<to-begin<<'\t'<<reason<<'\n';
        cursor_[r]=to;
        if(to!=begin)recordShadow(window,block,"PRIVATE",reason,width_-(to-begin),to-begin,
                                  {r},{begin},{to});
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
        if(deferred_mode_){
            // Store only alignment payload on disk; operation metadata stays small.
            // All coordinates and DNA were validated above BEFORE recording.
            DeferredEvent ev;
            ev.is_private=false;
            ev.window=window;
            ev.block=block;
            ev.reference_from=ref_from;
            ev.reference_to=ref_to;
            ev.column_begin=width_;
            ev.columns=msa.columns;
            for(std::size_t i=0;i<chosen.size();++i){
                const auto& aligned=msa.rows[i].bases;
                if(deferred_payload_bytes_>std::numeric_limits<Pos>::max()-aligned.size())
                    throw std::runtime_error("deferred payload offset overflow");
                const Pos offset=deferred_payload_bytes_;
                deferred_payload_.write(aligned.data(),static_cast<std::streamsize>(aligned.size()));
                if(!deferred_payload_)throw std::runtime_error("deferred payload write failure");
                deferred_payload_bytes_+=aligned.size();
                ev.rows.push_back(DeferredRow{chosen[i],begin[i],end[i],offset});
            }
            deferred_events_.push_back(std::move(ev));
        }else{
            for(std::size_t r=0;r<cursor_.size();++r){
                const auto it=std::find(chosen.begin(),chosen.end(),r);
                if(it==chosen.end())gaps(r,msa.columns);
                else write(r,msa.rows[static_cast<std::size_t>(it-chosen.begin())].bases);
            }
        }
        for(std::size_t i=0;i<chosen.size();++i){
            const auto r=chosen[i];cursor_[r]=end[i];
            journal_<<"ANCHORED_LOCAL_ABPOA\t"<<window<<'\t'<<block<<'\t'<<fasta_.reads()[r].id<<'\t'
                    <<begin[i]<<'\t'<<end[i]<<'\t'<<ref_from<<'\t'<<ref_to<<'\t'<<msa.columns
                    <<(rescued[i] ? "\tRESCUE_K9_10_HEURISTIC_NOT_VERIFIED\n" :
                                      "\tHEURISTIC_NOT_VERIFIED\n");
        }
        const auto old_width=width_;
        width_+=msa.columns;
        recordShadow(window,block,"ACCEPTED","LOCAL_ABPOA",old_width,msa.columns,chosen,begin,end);
    }
    void publish() {
        for(std::size_t r=0;r<cursor_.size();++r)
            if(cursor_[r]!=fasta_.reads()[r].bases)throw std::runtime_error("not all original DNA was consumed");
        if(!v32_dest_.empty())discoverPrivateBridges();
        if(!v33_dest_.empty())verifyPrivateBridgesLocally();
        if(!v33b_dest_.empty())verifyPrivateBridgeInteriors();
        if(deferred_mode_)replayDeferredAssembly();
        for(auto& o:spools_){o->flush();o->close();if(!*o)throw std::runtime_error("spool finalization failed");}
        // Validate a full logical partition of every row before publishing.
        // The record describes the pre-duplicate-sync construction, by design.
        if(shadow_enabled_){
            if(shadow_columns_!=width_ || shadow_cursor_!=cursor_)
                throw std::runtime_error("v3 shadow ledger does not cover authoritative Stage");
            shadow_.flush();shadow_.close();
            if(!shadow_)throw std::runtime_error("v3 shadow ledger finalization failed");
        }
        // Pre-reconciliation ledger is closed and validated above. The v3.3c
        // experimental refinement changes only the final replayed rows;
        // it publishes a separate authoritative edit log for those changes.
        if(!v33c_dest_.empty())reconcileNativePrivateBridges();
        // Experimental invariant: exactly identical input sequences may share
        // the same gapped MSA row. This changes no nucleotide or column count.
        // Synchronize private staged rows BEFORE publication and SP scoring.
        synchronizeExactDuplicateRows();
        tryGlobalQualityRealignment();
        // HAlign-4 native, conservative SP-affine four-read ultralong refinement.
        // Evaluated on PRIVATE rows; never touches short-read legacy aligner.
        // STAGE8_DEFAULT_MODE=OFF_UNTIL_HOLDOUT_VALIDATION
        {
            const char* refine_flag=std::getenv("HALIGN4_ULTRALONG_CONSERVATIVE_REFINE");
            const std::string mode=refine_flag?std::string(refine_flag):"0";
            if(mode!="0" && mode!="1")
                throw std::invalid_argument("HALIGN4_ULTRALONG_CONSERVATIVE_REFINE accepts only 0 or 1");
            if(mode=="1"){
                const auto refined=halign4_conservative::refine_staged_rows(dir_,cursor_.size(),
                    static_cast<std::size_t>(width_));
                width_=static_cast<Pos>(refined.columns);
                std::cerr<<"HALIGN4_CONSERVATIVE_REFINER"
                         <<"\texamined="<<refined.examined
                         <<"\taccepted="<<refined.accepted
                         <<"\tadded="<<refined.added_pairs
                         <<"\tlost="<<refined.lost_pairs
                         <<"\tscore_delta="<<refined.score_delta
                         <<"\told_columns="<<refined.old_columns
                         <<"\tnew_columns="<<refined.columns
                         <<"\tstatus="<<(refined.skipped?"SKIPPED_OUTSIDE_CAP_OR_ROW_COUNT":"NATIVE_CONSERVATIVE_SP_AFFINE")
                         <<"\n";
            }
        }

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
        try{
            fs::create_hard_link(dir_/"blocks.tsv",report_);
            if(shadow_enabled_)fs::create_hard_link(dir_/"provisional.tsv",shadow_dest_);
            // The proposal file is published LAST. It never changes FASTA/blocks.
            if(!v32_dest_.empty())fs::create_hard_link(dir_/"v32proposals.tsv",v32_dest_);
            if(!v33_dest_.empty())fs::create_hard_link(dir_/"v33local.tsv",v33_dest_);
            if(!v33b_dest_.empty())fs::create_hard_link(dir_/"v33binterior.tsv",v33b_dest_);
            if(!v33c_dest_.empty())fs::create_hard_link(dir_/"v33creconcile.tsv",v33c_dest_);
            if(std::getenv("HALIGN4_V33I_PROFILE_DAG")){
                auto dag_dest=out_;dag_dest += ".v33iprofile.tsv";
                fs::create_hard_link(dir_/"v33iprofile.tsv",dag_dest);
            }
            // Separate schema; do not append v3.3L records to v33iprofile.tsv.
            // Published last after full output DNA validation.
            if(std::getenv("HALIGN4_V33L_ANCHOR_BATCH")){
                auto anchor_dest=out_;anchor_dest += ".v33lanchor.tsv";
                fs::create_hard_link(dir_/"v33lanchor.tsv",anchor_dest);
            }
        }catch(...){
            std::error_code ec;
            fs::remove(out_,ec);fs::remove(report_,ec);
            // Do not remove shadow_dest_: a concurrent writer may own that path.
            // This is the final link operation, so our own shadow cannot have
            // been published if it failed.
            throw;
        }
    }
    std::ofstream& report(){return journal_;}
private:
    // v3.1: a REAL intermediate operation representation. In deferred mode,
    // the row spools are written exactly once, at publish(), by replaying these
    // validated operations. No homology rescue or choice of new blocks here.
    struct DeferredRow {
        std::size_t read;
        Pos from,to;
        Pos payload_offset;  // used only for ACCEPTED rows
    };
    struct DeferredEvent {
        bool is_private=false;
        Pos column_begin=0,columns=0;
        // Original first-pass provenance only. Never inferred from an oracle.
        Pos window=0,block=0,reference_from=0,reference_to=0;
        std::vector<DeferredRow> rows;
    };
    // v3.2: candidate-only search for unique exact forward-strand 31-mers.
    // No proposal is incorporated into Stage, no events are reordered and no
    // biological homology is assumed. An independent validation pass is needed.
    void discoverPrivateBridges(){
        if(!deferred_mode_)throw std::runtime_error("v3.2 requires deferred events");
        static constexpr Pos K=31, STRIDE=257, CHUNK=1<<16, SHIFT_BIN=8192;
        static constexpr std::uint64_t MASK=(std::uint64_t{1}<<62)-1;
        struct Range {Pos from,to;std::size_t event;bool is_private;};
        struct Seed {Pos pos;std::size_t event;unsigned sampled=0,source_occ=0,target_occ=0;Pos target_pos=0;};
        struct Hit {Pos source,target;std::size_t source_ev,target_ev;bool target_private;};
        const auto n=cursor_.size();
        std::vector<std::vector<Range>> intervals(n);
        for(std::size_t e=0;e<deferred_events_.size();++e){
            const auto& ev=deferred_events_[e];
            for(const auto& row:ev.rows){
                if(row.from<row.to)intervals[row.read].push_back({row.from,row.to,e,ev.is_private});
            }
        }
        // Scan the WHOLE original read using rolling exact 2-bit 31-mers;
        // uniqueness is assessed over the full read, not just private regions.
        const auto scan=[&](std::size_t r,const auto& onKmer){
            std::uint64_t code=0;unsigned valid=0;
            const Pos len=fasta_.reads()[r].bases;
            for(Pos begin=0;begin<len;){
                const Pos count=std::min(CHUNK,len-begin);
                const auto chunk=fasta_.slice(r,begin,count,CHUNK);
                for(std::size_t j=0;j<chunk.size();++j){
                    unsigned b=0;const char c=chunk[j];
                    if(c=='A')b=0;else if(c=='C')b=1;
                    else if(c=='G')b=2;else if(c=='T')b=3;
                    else {code=0;valid=0;continue;}
                    code=((code<<2)|b)&MASK;
                    if(valid<K)++valid;
                    if(valid==K)onKmer(begin+static_cast<Pos>(j)+1-K,code);
                }
                begin+=count;
            }
        };
        const auto eventOf=[&](std::size_t r,Pos pos)->const Range*{
            const auto& iv=intervals[r];
            auto it=std::upper_bound(iv.begin(),iv.end(),pos,[](Pos p,const Range& x){return p<x.from;});
            if(it==iv.begin())return nullptr;
            --it;return pos<it->to?&*it:nullptr;
        };
        std::ofstream out(dir_/"v32proposals.tsv",std::ios::binary|std::ios::trunc);
        if(!out)throw std::runtime_error("cannot create v3.2 proposal spool");
        out<<"# HALIGN4_V32_PRIVATE_BRIDGES CANDIDATE_ONLY NO_MSA_EDITS NO_HOMOLOGY_TRUTH\n";
        out<<"source_read\ttarget_read\tsource_event\ttarget_event\ttarget_kind\t"
              "source_start\tsource_end\ttarget_start\ttarget_end\tunique_31mer_anchors\t"
              "source_span\ttarget_span\tshift_bin\tdecision\n";
        std::uint64_t proposals=0,private_seeds=0,unique_hits=0;
        std::uint64_t cross_event_kmers_rejected=0;
        for(std::size_t a=0;a<n;++a){
            std::unordered_map<std::uint64_t,Seed> seeds;
            // Sample position is assigned relative to each PRIVATE interval,
            // not to absolute read zero. No species/read-specific parameters.
            for(const auto& iv:intervals[a]){
                if(!iv.is_private || iv.to-iv.from<K)continue;
                for(Pos pos=iv.from;pos<=iv.to-K;){
                    const auto bases=fasta_.slice(a,pos,K,K);
                    std::uint64_t key=0;bool valid=true;
                    for(char c:bases){
                        unsigned digit=0;
                        if(c=='A')digit=0;else if(c=='C')digit=1;
                        else if(c=='G')digit=2;else if(c=='T')digit=3;
                        else {valid=false;break;}
                        key=(key<<2)|digit;
                    }
                    if(valid){
                        auto& seed=seeds[key];
                        if(seed.sampled==0){seed.pos=pos;seed.event=iv.event;}
                        ++seed.sampled;
                        ++private_seeds;
                    }
                    if(pos>std::numeric_limits<Pos>::max()-STRIDE)break;
                    pos+=STRIDE;
                }
            }
            if(seeds.empty())continue;
            scan(a,[&](Pos, std::uint64_t key){
                auto it=seeds.find(key);
                if(it!=seeds.end() && it->second.source_occ<=1)++it->second.source_occ;
            });
            // Reject seeds that are nonunique across the ENTIRE source read.
            for(auto it=seeds.begin();it!=seeds.end();){
                if(it->second.sampled!=1 || it->second.source_occ!=1)it=seeds.erase(it);
                else ++it;
            }
            if(seeds.empty())continue;
            for(std::size_t b=0;b<n;++b){
                if(b==a)continue;
                for(auto& kv:seeds){kv.second.target_occ=0;kv.second.target_pos=0;}
                scan(b,[&](Pos pos,std::uint64_t key){
                    auto it=seeds.find(key);
                    if(it!=seeds.end()){
                        auto& seed=it->second;
                        if(seed.target_occ==0)seed.target_pos=pos;
                        if(seed.target_occ<=1)++seed.target_occ;
                    }
                });
                // Use both interval identities and a coarse offset bin;
                // strong proposals also require monotone, widely spaced anchors.
                using Group=std::tuple<std::size_t,std::size_t,std::int64_t>;
                std::map<Group,std::vector<Hit>> grouped;
                for(const auto& kv:seeds){
                    const auto& x=kv.second;
                    if(x.target_occ!=1)continue;
                    const auto* target=eventOf(b,x.target_pos);
                    if(!target)continue;
                    // A rolling 31-mer may start in this event but end in the
                    // next one. Event membership requires the FULL k-mer.
                    // eventOf() guarantees x.target_pos < target->to;
                    // subtraction avoids unsigned underflow on short events.
                    if(target->to-x.target_pos<K){
                        ++cross_event_kmers_rejected;
                        continue;
                    }
                    ++unique_hits;
                    const std::int64_t shift=static_cast<std::int64_t>(x.target_pos)-static_cast<std::int64_t>(x.pos);
                    // floor division for negative offsets
                    const std::int64_t bin=shift>=0? shift/static_cast<std::int64_t>(SHIFT_BIN)
                        :-((-shift+static_cast<std::int64_t>(SHIFT_BIN)-1)/static_cast<std::int64_t>(SHIFT_BIN));
                    grouped[{x.event,target->event,bin}].push_back({x.pos,x.target_pos,x.event,target->event,target->is_private});
                }
                for(auto& kv:grouped){
                    auto& hits=kv.second;
                    if(hits.size()<8)continue;
                    std::sort(hits.begin(),hits.end(),[](const Hit& x,const Hit& y){
                        return x.source==y.source?x.target<y.target:x.source<y.source;
                    });
                    // Greedy ordered support: conservative audit only.
                    std::vector<Hit> chain;
                    for(const auto& h:hits){
                        if(chain.empty() || (h.source>chain.back().source && h.target>chain.back().target))
                            chain.push_back(h);
                    }
                    if(chain.size()<8)continue;
                    const Pos src_span=chain.back().source-chain.front().source;
                    const Pos dst_span=chain.back().target-chain.front().target;
                    if(src_span<4096 || dst_span<4096)continue;
                    const auto& first=chain.front(),last=chain.back();
                    out<<fasta_.reads()[a].id<<'\t'<<fasta_.reads()[b].id<<'\t'
                       <<first.source_ev<<'\t'<<first.target_ev<<'\t'
                       <<(first.target_private?"PRIVATE":"ACCEPTED")<<'\t'
                       <<first.source<<'\t'<<(last.source+K)<<'\t'
                       <<first.target<<'\t'<<(last.target+K)<<'\t'
                       <<chain.size()<<'\t'<<src_span<<'\t'<<dst_span<<'\t'
                       <<std::get<2>(kv.first)<<'\t'
                       <<"CANDIDATE_ONLY_REQUIRES_GLOBAL_CONFLICT_CHECK\n";
                    ++proposals;
                }
            }
        }
        out.flush();out.close();
        if(!out)throw std::runtime_error("cannot finalize v3.2 proposal spool");
        std::cerr<<"HALIGN4_V32_PRIVATE_BRIDGES"
                 <<"\tproposals="<<proposals
                 <<"\tprivate_sampled_kmers="<<private_seeds
                 <<"\tunique_pair_hits="<<unique_hits
                 <<"\tcross_event_kmers_rejected="<<cross_event_kmers_rejected
                 <<"\tstatus=CANDIDATE_ONLY_NO_MSA_EDITS\n";
    }
    // v3.3a: use the SAME native abPOA library to validate the ends of
    // candidate regions. This is a bounded LOCAL sample, not an assertion
    // that the full proposed span is homologous or safe to commit to the MSA.
    // Do not alter DeferredEvent, journal, shadow, DNA or output columns.
    void verifyPrivateBridgesLocally(){
        if(!deferred_mode_ || v32_dest_.empty())
            throw std::runtime_error("v3.3 local gate requires candidate-only deferred mode");
        struct Candidate {
            std::size_t ordinal=0;
            std::string a,b,kind;
            Pos a0=0,a1=0,b0=0,b1=0,anchors=0;
        };
        const auto path=dir_/"v32proposals.tsv";
        std::ifstream in(path,std::ios::binary);
        if(!in)throw std::runtime_error("cannot read v3.2 candidate spool");
        std::string line;
        if(!std::getline(in,line) || line.find("HALIGN4_V32_PRIVATE_BRIDGES")==std::string::npos)
            throw std::runtime_error("v3.3 candidate provenance mismatch");
        if(!std::getline(in,line) || line!="source_read\ttarget_read\tsource_event\ttarget_event\ttarget_kind\tsource_start\tsource_end\ttarget_start\ttarget_end\tunique_31mer_anchors\tsource_span\ttarget_span\tshift_bin\tdecision")
            throw std::runtime_error("v3.3 candidate schema mismatch");
        const auto number33=[](const std::string& field)->Pos {
            if(field.empty() || field.size()>20)throw std::runtime_error("invalid candidate numeric field");
            Pos value=0;
            for(char c:field){
                if(c<'0'||c>'9'||value>(std::numeric_limits<Pos>::max()-static_cast<unsigned>(c-'0'))/10)
                    throw std::runtime_error("invalid candidate numeric field");
                value=value*10+static_cast<unsigned>(c-'0');
            }
            return value;
        };
        std::vector<Candidate> all;
        std::map<std::string,std::size_t> ids;
        for(std::size_t r=0;r<fasta_.reads().size();++r)ids.emplace(fasta_.reads()[r].id,r);
        while(std::getline(in,line)){
            if(line.empty())continue;
            std::vector<std::string> f;
            std::size_t from=0;
            while(true){const auto end=line.find('\t',from);f.push_back(line.substr(from,end==std::string::npos?end:end-from));if(end==std::string::npos)break;from=end+1;}
            if(f.size()!=14 || !ids.count(f[0]) || !ids.count(f[1]) || f[0]==f[1])
                throw std::runtime_error("v3.3 candidate row invalid");
            Candidate c;
            c.ordinal=all.size()+1;c.a=f[0];c.b=f[1];c.kind=f[4];
            c.a0=number33(f[5]);c.a1=number33(f[6]);
            c.b0=number33(f[7]);c.b1=number33(f[8]);c.anchors=number33(f[9]);
            const auto source_event=number33(f[2]),target_event=number33(f[3]);
            if(source_event>=deferred_events_.size()||target_event>=deferred_events_.size()||
               !deferred_events_[static_cast<std::size_t>(source_event)].is_private ||
               deferred_events_[static_cast<std::size_t>(target_event)].is_private!=(c.kind=="PRIVATE") ||
               c.anchors<8 || c.a1<=c.a0 || c.b1<=c.b0 ||
               c.a1>fasta_.reads()[ids.at(c.a)].bases || c.b1>fasta_.reads()[ids.at(c.b)].bases)
                throw std::runtime_error("v3.3 candidate out of bounds");
            const auto fullyContained=[&](std::size_t ev,std::size_t read,Pos start,Pos stop){
                for(const auto& row:deferred_events_[ev].rows)
                    if(row.read==read && row.from<=start && stop<=row.to)return true;
                return false;
            };
            if(!fullyContained(static_cast<std::size_t>(source_event),ids.at(c.a),c.a0,c.a1) ||
               !fullyContained(static_cast<std::size_t>(target_event),ids.at(c.b),c.b0,c.b1))
                throw std::runtime_error("v3.3 candidate escaped its native event");
            all.push_back(c);
        }
        if(!in.eof() && in.bad())throw std::runtime_error("v3.3 candidate spool read failure");
        std::ofstream out(dir_/"v33local.tsv",std::ios::binary|std::ios::trunc);
        if(!out)throw std::runtime_error("cannot create v3.3 local gate spool");
        out<<"# HALIGN4_V33_LOCAL_GATE NATIVE_ABPOA_SAMPLE_ONLY NO_MSA_EDITS NO_HOMOLOGY_TRUTH\n";
        out<<"ordinal\tsource_read\ttarget_read\ttarget_kind\tunique_31mer_anchors\tstatus\tfirst_paired_pct\tfirst_identity_pct\tlast_paired_pct\tlast_identity_pct\tnote\n";
        const auto maxPerPairRaw=std::getenv("HALIGN4_V33_MAX_PER_PAIR");
        unsigned maxPerPair=4;
        if(maxPerPairRaw){
            const auto v=number33(maxPerPairRaw);
            if(v<1 || v>100)throw std::invalid_argument("HALIGN4_V33_MAX_PER_PAIR must be between 1 and 100");
            maxPerPair=static_cast<unsigned>(v);
        }
        std::vector<std::size_t> ranked(all.size());
        for(std::size_t i=0;i<ranked.size();++i)ranked[i]=i;
        std::sort(ranked.begin(),ranked.end(),[&](std::size_t a,std::size_t b){
            return all[a].anchors!=all[b].anchors?all[a].anchors>all[b].anchors:all[a].ordinal<all[b].ordinal;
        });
        std::map<std::pair<std::string,std::string>,std::vector<std::size_t>> chosen;
        std::vector<bool> selected(all.size(),false);
        const auto overlap=[](Pos a0,Pos a1,Pos b0,Pos b1)->Pos{
            return std::max(a0,b0)<std::min(a1,b1)?std::min(a1,b1)-std::max(a0,b0):0;
        };
        std::uint64_t selected_count=0,skipped_overlap=0;
        for(const auto idx:ranked){
            const auto& c=all[idx];
            const auto key=std::minmax(c.a,c.b);
            const std::pair<std::string,std::string> canonical{key.first,key.second};
            auto& other=chosen[canonical];
            if(other.size()>=maxPerPair)continue;
            const Pos ca0=c.a==canonical.first?c.a0:c.b0;
            const Pos ca1=c.a==canonical.first?c.a1:c.b1;
            const Pos cb0=c.a==canonical.first?c.b0:c.a0;
            const Pos cb1=c.a==canonical.first?c.b1:c.a1;
            bool duplicate=false;
            for(const auto oldIndex:other){
                const auto& x=all[oldIndex];
                const Pos xa0=x.a==canonical.first?x.a0:x.b0;
                const Pos xa1=x.a==canonical.first?x.a1:x.b1;
                const Pos xb0=x.a==canonical.first?x.b0:x.a0;
                const Pos xb1=x.a==canonical.first?x.b1:x.a1;
                if(overlap(ca0,ca1,xa0,xa1)*2>=std::min(ca1-ca0,xa1-xa0) &&
                   overlap(cb0,cb1,xb0,xb1)*2>=std::min(cb1-cb0,xb1-xb0)){
                    duplicate=true;break;
                }
            }
            if(duplicate){++skipped_overlap;continue;}
            other.push_back(idx);selected[idx]=true;++selected_count;
        }
        static constexpr Pos SAMPLE=2048;
        std::uint64_t passed=0,failed=0,errors=0;
        for(std::size_t i=0;i<all.size();++i){
            const auto& c=all[i];
            out<<c.ordinal<<'\t'<<c.a<<'\t'<<c.b<<'\t'<<c.kind<<'\t'<<c.anchors<<'\t';
            if(!selected[i]){out<<"NOT_SAMPLED\tNA\tNA\tNA\tNA\tBUDGET_OR_OVERLAP\n";continue;}
            const Pos len=std::min({SAMPLE,c.a1-c.a0,c.b1-c.b0});
            bool ok=true,errored=false;
            double paired_pct[2]={0,0},identity_pct[2]={0,0};
            for(int end=0;end<2;++end){
                const Pos pa=end==0?c.a0:c.a1-len;
                const Pos pb=end==0?c.b0:c.b1-len;
                try{
                    std::vector<native_msa::Sequence> rows={
                        {c.a,fasta_.slice(ids.at(c.a),pa,len,SAMPLE)},
                        {c.b,fasta_.slice(ids.at(c.b),pb,len,SAMPLE)}};
                    native_msa::Options opts;
                    opts.max_sequences=2;
                    opts.max_sequence_bases=SAMPLE;
                    opts.max_total_bases=2*SAMPLE;
                    const auto aligned=native_msa::align(rows,opts);
                    if(aligned.rows.size()!=2 || aligned.columns==0 ||
                       aligned.rows[0].bases.size()!=aligned.columns ||
                       aligned.rows[1].bases.size()!=aligned.columns){ok=false;continue;}
                    Pos paired=0,matches=0;
                    for(std::size_t k=0;k<aligned.columns;++k){
                        const char a=aligned.rows[0].bases[k],b=aligned.rows[1].bases[k];
                        if(a!='-' && b!='-'){++paired;if(a==b && a!='N')++matches;}
                    }
                    paired_pct[end]=100.0*static_cast<double>(paired)/static_cast<double>(len);
                    identity_pct[end]=paired?100.0*static_cast<double>(matches)/static_cast<double>(paired):0;
                    if(paired_pct[end]<65.0 || identity_pct[end]+1e-8<100.0*v33_min_identity_)ok=false;
                }catch(const std::exception& ex){
                    std::cerr<<"HALIGN4_V33_LOCAL_GATE\tordinal="<<c.ordinal<<"\tsample="<<end
                             <<"\terror="<<ex.what()<<"\n";
                    errored=true;ok=false;
                }
            }
            if(errored){++errors;out<<"ALIGN_ERROR";}
            else if(ok){++passed;out<<"LOCAL_SAMPLE_PASS";}
            else {++failed;out<<"LOCAL_SAMPLE_FAIL";}
            out<<'\t'<<paired_pct[0]<<'\t'<<identity_pct[0]
               <<'\t'<<paired_pct[1]<<'\t'<<identity_pct[1]
               <<"\tLOCAL_SAMPLE_ONLY_NOT_GLOBAL_RECONCILIATION\n";
        }
        out.flush();out.close();
        if(!out)throw std::runtime_error("cannot finalize v3.3 local gate spool");
        std::cerr<<"HALIGN4_V33_LOCAL_GATE\tproposals="<<all.size()
                 <<"\tselected="<<selected_count
                 <<"\tpassed="<<passed
                 <<"\tfailed="<<failed
                 <<"\terrors="<<errors
                 <<"\tduplicates_skipped="<<skipped_overlap
                 <<"\tstatus=SAMPLE_ONLY_NO_MSA_EDITS\n";
    }
    // v3.3b: examine the INSIDE of candidate spans whose endpoint samples passed.
    // This is read-only relative to the MSA: even INTERIOR_SAMPLE_PASS does not
    // authorize global homology, conflict resolution or assembly modification.
    void verifyPrivateBridgeInteriors(){
        if(v33_dest_.empty() || v32_dest_.empty() || !deferred_mode_)
            throw std::runtime_error("v3.3b interior gate requires local gate and candidate spool");
        const auto split=[](const std::string& row){
            std::vector<std::string> fields;std::size_t start=0;
            while(true){const auto end=row.find('\t',start);
                fields.push_back(row.substr(start,end==std::string::npos?end:end-start));
                if(end==std::string::npos)break;
                start=end+1;
            }
            return fields;
        };
        const auto parsePos=[](const std::string& value)->Pos {
            if(value.empty() || value.size()>20)throw std::runtime_error("v3.3b numeric field invalid");
            Pos num=0;
            for(char c:value){
                if(c<'0' || c>'9' ||
                   num>(std::numeric_limits<Pos>::max()-static_cast<unsigned>(c-'0'))/10)
                    throw std::runtime_error("v3.3b numeric field invalid");
                num=num*10+static_cast<unsigned>(c-'0');
            }
            return num;
        };
        std::ifstream candidate(dir_/"v32proposals.tsv",std::ios::binary);
        std::ifstream local(dir_/"v33local.tsv",std::ios::binary);
        if(!candidate || !local)throw std::runtime_error("v3.3b missing local/candidate spool");
        std::string line;
        if(!std::getline(candidate,line) || line.find("HALIGN4_V32_PRIVATE_BRIDGES")==std::string::npos ||
           !std::getline(candidate,line) ||
           line!="source_read\ttarget_read\tsource_event\ttarget_event\ttarget_kind\tsource_start\tsource_end\ttarget_start\ttarget_end\tunique_31mer_anchors\tsource_span\ttarget_span\tshift_bin\tdecision")
            throw std::runtime_error("v3.3b unexpected candidate provenance/schema");
        if(!std::getline(local,line) || line.find("HALIGN4_V33_LOCAL_GATE")==std::string::npos ||
           !std::getline(local,line) ||
           line!="ordinal\tsource_read\ttarget_read\ttarget_kind\tunique_31mer_anchors\tstatus\tfirst_paired_pct\tfirst_identity_pct\tlast_paired_pct\tlast_identity_pct\tnote")
            throw std::runtime_error("v3.3b unexpected local-gate provenance/schema");
        std::map<std::string,std::size_t> ids;
        for(std::size_t r=0;r<fasta_.reads().size();++r)ids.emplace(fasta_.reads()[r].id,r);
        std::ofstream out(dir_/"v33binterior.tsv",std::ios::binary|std::ios::trunc);
        if(!out)throw std::runtime_error("v3.3b cannot create report spool");
        out<<"# HALIGN4_V33B_INTERIOR_GATE THREE_INTERNAL_ABPOA_SAMPLES NO_MSA_EDITS NO_HOMOLOGY_TRUTH\n";
        out<<"ordinal\tsource_read\ttarget_read\ttarget_kind\tanchors\tprevious_status\tstatus"
           <<"\tquarter_paired_pct\tquarter_identity_pct\tmiddle_paired_pct\tmiddle_identity_pct"
           <<"\tthreequarter_paired_pct\tthreequarter_identity_pct\tnote\n";
        static constexpr Pos PROBE=2048;
        std::uint64_t considered=0,passed=0,failed=0,errors=0,skipped=0,ordinal=0;
        std::string cr,lr;
        while(std::getline(candidate,cr)){
            if(cr.empty())continue;
            if(!std::getline(local,lr))throw std::runtime_error("v3.3b local report truncated");
            const auto c=split(cr),g=split(lr);++ordinal;
            if(c.size()!=14 || g.size()!=11 ||
               g[0]!=std::to_string(ordinal) ||
               g[1]!=c[0] || g[2]!=c[1] || g[3]!=c[4] || g[4]!=c[9] ||
               !ids.count(c[0]) || !ids.count(c[1]) || c[0]==c[1])
                throw std::runtime_error("v3.3b local/candidate reports disagree");
            const Pos a0=parsePos(c[5]),a1=parsePos(c[6]);
            const Pos b0=parsePos(c[7]),b1=parsePos(c[8]);
            if(a0>=a1 || b0>=b1 || a1>fasta_.reads()[ids.at(c[0])].bases ||
               b1>fasta_.reads()[ids.at(c[1])].bases)
                throw std::runtime_error("v3.3b invalid span coordinates");
            out<<ordinal<<'\t'<<c[0]<<'\t'<<c[1]<<'\t'<<c[4]<<'\t'<<c[9]<<'\t'<<g[5]<<'\t';
            if(g[5]!="LOCAL_SAMPLE_PASS"){
                ++skipped;
                out<<"SKIPPED_PRIOR_GATE\tNA\tNA\tNA\tNA\tNA\tNA\tNOT_PROMOTED\n";
                continue;
            }
            ++considered;
            const Pos sample=std::min({PROBE,a1-a0,b1-b0});
            bool ok=true,error=false;
            std::array<double,3> pairs{{0,0,0}},ident{{0,0,0}};
            const std::array<Pos,3> fractions{{25,50,75}};
            for(std::size_t k=0;k<3;++k){
                const Pos pa=a0+(a1-a0-sample)*fractions[k]/100;
                const Pos pb=b0+(b1-b0-sample)*fractions[k]/100;
                try{
                    std::vector<native_msa::Sequence> rows={
                        {c[0],fasta_.slice(ids.at(c[0]),pa,sample,PROBE)},
                        {c[1],fasta_.slice(ids.at(c[1]),pb,sample,PROBE)}};
                    native_msa::Options opts;
                    opts.max_sequences=2;
                    opts.max_sequence_bases=PROBE;
                    opts.max_total_bases=2*PROBE;
                    const auto a=native_msa::align(rows,opts);
                    if(a.rows.size()!=2 || !a.columns ||
                       a.rows[0].bases.size()!=a.columns || a.rows[1].bases.size()!=a.columns){
                        ok=false;continue;
                    }
                    Pos paired=0,matches=0;
                    for(std::size_t j=0;j<a.columns;++j){
                        const char x=a.rows[0].bases[j],y=a.rows[1].bases[j];
                        if(x!='-' && y!='-'){++paired;if(x==y && x!='N')++matches;}
                    }
                    pairs[k]=100.0*static_cast<double>(paired)/static_cast<double>(sample);
                    ident[k]=paired?100.0*static_cast<double>(matches)/static_cast<double>(paired):0.0;
                    if(pairs[k]<65.0 || ident[k]+1e-8<100.0*v33_min_identity_)ok=false;
                }catch(const std::exception& e){
                    std::cerr<<"HALIGN4_V33B_INTERIOR_GATE\tordinal="<<ordinal
                             <<"\tprobe="<<k<<"\terror="<<e.what()<<'\n';
                    ok=false;error=true;
                }
            }
            if(error){++errors;out<<"INTERIOR_ALIGN_ERROR";}
            else if(ok){++passed;out<<"INTERIOR_SAMPLE_PASS";}
            else {++failed;out<<"INTERIOR_SAMPLE_FAIL";}
            for(std::size_t k=0;k<3;++k)out<<'\t'<<pairs[k]<<'\t'<<ident[k];
            out<<"\tSAMPLES_ONLY_NOT_GLOBAL_COMMIT\n";
        }
        if(!candidate.eof() && candidate.bad())throw std::runtime_error("v3.3b read error in candidates");
        if(std::getline(local,line))throw std::runtime_error("v3.3b extra local report rows");
        if(local.bad())throw std::runtime_error("v3.3b read error in local report");
        out.flush();out.close();
        if(!out)throw std::runtime_error("v3.3b cannot finalize interior report");
        std::cerr<<"HALIGN4_V33B_INTERIOR_GATE\tproposals="<<ordinal
                 <<"\tconsidered="<<considered<<"\tpassed="<<passed
                 <<"\tfailed="<<failed<<"\terrors="<<errors
                 <<"\tskipped="<<skipped
                 <<"\tstatus=INTERIOR_SAMPLE_ONLY_NO_MSA_EDITS\n";
    }
    // v3.3c: first ACTUAL native MSA reconstruction.
    // Only consume complete PRIVATE events, using full-span pairwise abPOA.
    // Existing ACCEPTED participants are never realigned against each other:
    // PRIVATE->ACCEPTED is a gap-column preserving insertion into the profile.
    // PRIVATE->PRIVATE coalesces two disjoint gap-only events.
    // Never commit proposals until *full* local alignment and cursor order pass.
    void reconcileNativePrivateBridges(){
        if(!deferred_mode_ || v33b_dest_.empty() || v32_dest_.empty())
            throw std::runtime_error("v3.3c requires deferred replay and all v3.3 evidence");
        static constexpr Pos COPY_CHUNK=1<<16;
        // v3.3d: opt-in partial PRIVATE -> ACCEPTED rescue. This is an
        // experimental extension of v3.3c, never enabled for legacy runs.
        bool partial_enabled=false;
        if(const char* flag=std::getenv("HALIGN4_V33D_PARTIAL_RECONCILE")){
            if(std::string(flag)!="1")
                throw std::invalid_argument("HALIGN4_V33D_PARTIAL_RECONCILE accepts only 1");
            partial_enabled=true;
        }
        // v3.3f: opt-in assembly of several compatible private/private
        // anchored windows. In particular, PRIVATE targets must not be excluded
        // simply because both containing events are longer than max_bases.
        bool private_private_windows=false;
        if(const char* flag=std::getenv("HALIGN4_V33F_PRIVATE_PRIVATE_WINDOWS")){
            if(std::string(flag)!="1")
                throw std::invalid_argument("HALIGN4_V33F_PRIVATE_PRIVATE_WINDOWS accepts only 1");
            if(!partial_enabled)
                throw std::invalid_argument("v3.3f needs HALIGN4_V33D_PARTIAL_RECONCILE=1");
            private_private_windows=true;
        }
        // v3.3i: post-v3.3f additive profile-DAG reconciliation. Unlike
        // preemptive triples, this can never break an old shared column.
        bool profile_dag_enabled=false;
        if(const char* flag=std::getenv("HALIGN4_V33I_PROFILE_DAG")){
            if(std::string(flag)!="1" || !private_private_windows)
                throw std::invalid_argument("v3.3i requires HALIGN4_V33F_PRIVATE_PRIVATE_WINDOWS=1 and accepts only 1");
            profile_dag_enabled=true;
        }
        Pos profile_max_attempts=8;
        if(const char* value=std::getenv("HALIGN4_V33I_MAX_ATTEMPTS")){
            profile_max_attempts=number(value);
            if(profile_max_attempts<1 || profile_max_attempts>100)
                throw std::invalid_argument("HALIGN4_V33I_MAX_ATTEMPTS must be 1..100");
        }
        Pos profile_max_dag_checks=6;
        if(const char* value=std::getenv("HALIGN4_V33I_MAX_DAG_CHECKS")){
            profile_max_dag_checks=number(value);
            if(profile_max_dag_checks<1 || profile_max_dag_checks>100)
                throw std::invalid_argument("HALIGN4_V33I_MAX_DAG_CHECKS must be 1..100");
        }
        Pos profile_window=2048;
        if(const char* value=std::getenv("HALIGN4_V33I_WINDOW")){
            profile_window=number(value);
            if(profile_window<512 || profile_window>8192)
                throw std::invalid_argument("HALIGN4_V33I_WINDOW must be 512..8192");
        }
        // v3.3j: evaluate several positions within an already-qualified
        // proposal before asking the profile DAG to reconcile its columns.
        // Opt-in: leaving this flag unset keeps v3.3i's center-only behavior.
        bool profile_probe_sweep=false;
        if(const char* flag=std::getenv("HALIGN4_V33J_PROBE_SWEEP")){
            if(std::string(flag)!="1" || !profile_dag_enabled)
                throw std::invalid_argument("v3.3j requires HALIGN4_V33I_PROFILE_DAG=1 and accepts only 1");
            profile_probe_sweep=true;
        }
        Pos profile_probe_count=3;
        if(const char* value=std::getenv("HALIGN4_V33J_PROBES")){
            profile_probe_count=number(value);
            if(profile_probe_count!=3 && profile_probe_count!=5)
                throw std::invalid_argument("HALIGN4_V33J_PROBES must be 3 or 5");
        }
        // v3.3k: run the proven v3.3i center pass FIRST, then probe only
        // non-central positions on that same, already updated profile.
        // The second DAG pass cannot split existing co-column residue pairs.
        bool profile_additive_sweep=false;
        if(const char* flag=std::getenv("HALIGN4_V33K_ADDITIVE_SWEEP")){
            if(std::string(flag)!="1" || !profile_dag_enabled || profile_probe_sweep)
                throw std::invalid_argument("v3.3k requires V33I_PROFILE_DAG=1, and V33J_PROBE_SWEEP must be unset");
            profile_additive_sweep=true;
        }
        Pos k_max_attempts=20;
        if(const char* value=std::getenv("HALIGN4_V33K_MAX_ATTEMPTS")){
            k_max_attempts=number(value);
            if(k_max_attempts<1 || k_max_attempts>100)
                throw std::invalid_argument("HALIGN4_V33K_MAX_ATTEMPTS must be 1..100");
        }
        Pos k_max_dag_checks=8;
        if(const char* value=std::getenv("HALIGN4_V33K_MAX_DAG_CHECKS")){
            k_max_dag_checks=number(value);
            if(k_max_dag_checks<1 || k_max_dag_checks>100)
                throw std::invalid_argument("HALIGN4_V33K_MAX_DAG_CHECKS must be 1..100");
        }
        // v3.3L: exact globally unique anchors + multi-candidate batch DAG.
        // Off by default, and requires the validated v3.3k two-phase pipeline.
        bool v33l_anchor_batch=false;
        if(const char* flag=std::getenv("HALIGN4_V33L_ANCHOR_BATCH")){
            if(std::string(flag)!="1" || !profile_dag_enabled || !profile_additive_sweep)
                throw std::invalid_argument("v3.3L anchor batch requires V33I_PROFILE_DAG=1 and V33K_ADDITIVE_SWEEP=1");
            v33l_anchor_batch=true;
        }
        Pos v33l_max_candidates=24;
        if(const char* raw=std::getenv("HALIGN4_V33L_MAX_CANDIDATES")){
            v33l_max_candidates=number(raw);
            if(v33l_max_candidates<1 || v33l_max_candidates>64)
                throw std::invalid_argument("HALIGN4_V33L_MAX_CANDIDATES must be 1..64");
        }
        Pos v33l_max_batches=6;
        if(const char* raw=std::getenv("HALIGN4_V33L_MAX_BATCHES")){
            v33l_max_batches=number(raw);
            if(v33l_max_batches<1 || v33l_max_batches>16)
                throw std::invalid_argument("HALIGN4_V33L_MAX_BATCHES must be 1..16");
        }
        Pos profile_max_columns=20000000;
        if(const char* value=std::getenv("HALIGN4_V33I_MAX_COLUMNS")){
            profile_max_columns=number(value);
            if(profile_max_columns<100000 || profile_max_columns>40000000)
                throw std::invalid_argument("HALIGN4_V33I_MAX_COLUMNS must be 100000..40000000");
        }
        Pos max_pp_windows=64;
        if(const char* cap=std::getenv("HALIGN4_V33F_MAX_WINDOWS_PER_PAIR")){
            max_pp_windows=number(cap);
            if(max_pp_windows<1 || max_pp_windows>256)
                throw std::invalid_argument("HALIGN4_V33F_MAX_WINDOWS_PER_PAIR must be 1..256");
        }
        Pos max_private=6000000;
        if(const char* cap=std::getenv("HALIGN4_V33D_MAX_PRIVATE_BASES")){
            max_private=number(cap);
            if(max_private<32768 || max_private>20000000)
                throw std::invalid_argument("HALIGN4_V33D_MAX_PRIVATE_BASES must be 32768..20000000");
        }
        Pos max_bases=32768;
        if(const char* cap=std::getenv("HALIGN4_V33C_MAX_BASES")){
            max_bases=number(cap);
            if(max_bases<2048 || max_bases>100000)
                throw std::invalid_argument("HALIGN4_V33C_MAX_BASES must be 2048..100000");
        }
        // A candidate may occupy only a small anchored interval within a much
        // larger ACCEPTED event. This cap controls only temporary profile memory.
        Pos max_target_columns=12000000;
        if(const char* cap=std::getenv("HALIGN4_V33E_MAX_TARGET_COLUMNS")){
            max_target_columns=number(cap);
            if(max_target_columns<32768 || max_target_columns>20000000)
                throw std::invalid_argument("HALIGN4_V33E_MAX_TARGET_COLUMNS must be 32768..20000000");
        }
        Pos local_window=8192;
        if(const char* cap=std::getenv("HALIGN4_V33E_WINDOW")){
            local_window=number(cap);
            if(local_window<512 || local_window>100000)
                throw std::invalid_argument("HALIGN4_V33E_WINDOW must be 512..100000");
        }
        struct Proposal {
            std::size_t a=0,b=0,source_e=0,target_e=0;
            Pos anchors=0,source_lo=0,source_hi=0,target_lo=0,target_hi=0;
            std::string kind;
            Pos ordinal=0;
        };
        std::map<std::string,std::size_t> ids;
        for(std::size_t r=0;r<fasta_.reads().size();++r)
            ids.emplace(fasta_.reads()[r].id,r);
        std::ifstream proposals(dir_/"v32proposals.tsv",std::ios::binary);
        std::ifstream gated(dir_/"v33binterior.tsv",std::ios::binary);
        if(!proposals || !gated)throw std::runtime_error("v3.3c missing candidate/gate reports");
        std::string line;
        if(!std::getline(proposals,line) ||
           line.find("HALIGN4_V32_PRIVATE_BRIDGES")==std::string::npos ||
           !std::getline(proposals,line) ||
           line!="source_read\ttarget_read\tsource_event\ttarget_event\ttarget_kind\tsource_start\tsource_end\ttarget_start\ttarget_end\tunique_31mer_anchors\tsource_span\ttarget_span\tshift_bin\tdecision")
            throw std::runtime_error("v3.3c candidate schema mismatch");
        if(!std::getline(gated,line) ||
           line.find("HALIGN4_V33B_INTERIOR_GATE")==std::string::npos ||
           !std::getline(gated,line) || line.find("ordinal\tsource_read\ttarget_read\t")!=0)
            throw std::runtime_error("v3.3c interior gate schema mismatch");
        std::vector<Proposal> todo;
        std::uint64_t ordinal=0,qualified=0;
        std::string p_row,g_row;
        while(std::getline(proposals,p_row)){
            if(p_row.empty())continue;
            if(!std::getline(gated,g_row))throw std::runtime_error("v3.3c gate truncated");
            const auto p=tabs(p_row),g=tabs(g_row);++ordinal;
            if(p.size()!=14 || g.size()!=14 || g[0]!=std::to_string(ordinal) ||
               g[1]!=p[0] || g[2]!=p[1] || g[3]!=p[4] || g[4]!=p[9])
                throw std::runtime_error("v3.3c candidate/gate ordinal mismatch");
            if(g[6]!="INTERIOR_SAMPLE_PASS")continue;
            ++qualified;
            if(!ids.count(p[0])||!ids.count(p[1])||p[0]==p[1])
                throw std::runtime_error("v3.3c invalid read IDs");
            Proposal q;
            q.a=ids.at(p[0]);q.b=ids.at(p[1]);
            q.source_e=static_cast<std::size_t>(number(p[2]));
            q.target_e=static_cast<std::size_t>(number(p[3]));
            q.kind=p[4];q.anchors=number(p[9]);q.ordinal=ordinal;
            q.source_lo=number(p[5]);q.source_hi=number(p[6]);
            q.target_lo=number(p[7]);q.target_hi=number(p[8]);
            if(q.anchors<8 || q.source_e>=deferred_events_.size() ||
               q.target_e>=deferred_events_.size() || q.source_e==q.target_e)
                continue;
            const auto& se=deferred_events_[q.source_e];
            const auto& te=deferred_events_[q.target_e];
            if(!se.is_private || se.rows.size()!=1 || se.rows[0].read!=q.a ||
               (q.kind=="PRIVATE")!=te.is_private ||
               (te.is_private && (te.rows.size()!=1 || te.rows[0].read!=q.b)))continue;
            const auto found=std::find_if(te.rows.begin(),te.rows.end(),[&](const DeferredRow& r){return r.read==q.b;});
            if(found==te.rows.end())continue;
            // Do not infer that an arbitrary inner k-mer represents the whole
            // event; a complete native alignment is mandatory below.
            if(number(p[5])<se.rows[0].from || number(p[6])>se.rows[0].to ||
               number(p[7])<found->from || number(p[8])>found->to)continue;
            todo.push_back(std::move(q));
        }
        if(std::getline(gated,line))throw std::runtime_error("v3.3c extra gate records");
        if(proposals.bad()||gated.bad())throw std::runtime_error("v3.3c evidence read error");
        // Higher support first. Equal support deterministic by event/ordinal.
        std::sort(todo.begin(),todo.end(),[](const Proposal& x,const Proposal& y){
            if(x.anchors!=y.anchors)return x.anchors>y.anchors;
            if(x.kind!=y.kind)return x.kind=="ACCEPTED";
            return x.ordinal<y.ordinal;
        });
        const auto n=fasta_.reads().size();
        std::vector<bool> used(deferred_events_.size(),false);
        std::map<std::size_t,std::vector<std::string>> replacement;
        std::set<std::size_t> removed;
        std::vector<std::ifstream> original(n);
        for(std::size_t r=0;r<n;++r){
            const auto path=dir_/("read_"+std::to_string(r)+".raw");
            original[r].open(path,std::ios::binary);
            if(!original[r] || fs::file_size(path)!=width_)
                throw std::runtime_error("v3.3c cannot read replayed row spool");
        }
        const auto readOld=[&](std::size_t r,const DeferredEvent& ev)->std::string {
            const Pos cap=(partial_enabled?max_target_columns:(2*max_bases+65536));
            if(ev.columns>cap)
                throw std::runtime_error("v3.3e event exceeds supported profile buffer");
            std::string result(static_cast<std::size_t>(ev.columns),'\0');
            auto& in=original[r];in.clear();
            in.seekg(static_cast<std::streamoff>(ev.column_begin));
            in.read(result.data(),static_cast<std::streamsize>(result.size()));
            if(in.gcount()!=static_cast<std::streamsize>(result.size()))
                throw std::runtime_error("v3.3c truncated original alignment");
            return result;
        };
        std::ofstream report(dir_/"v33creconcile.tsv",std::ios::binary|std::ios::trunc);
        if(!report)throw std::runtime_error("v3.3c cannot create reconciliation log");
        report<<"# HALIGN4_V33C_NATIVE_RECONCILE POST_REPLAY ACTUAL_MSA_EDITS ";
        report<<"PRIOR_BLOCKS_AND_SHADOW_REMAIN_FIRST_PASS\n";
        report<<"ordinal\tsource_read\ttarget_read\tprivate_event\ttarget_event\tmode\tanchors"
              "\told_private_columns\told_target_columns\tnew_columns\tpaired_pct\tidentity_pct\tstatus\n";
        Pos attempts=0,commits=0,commit_accepted=0,commit_private=0,partial_commits=0;
        std::map<std::string,Pos> skip;
        const auto mark=[&](int pass,const char* label){if(pass==1)++skip[label];};
        std::set<std::pair<std::size_t,std::size_t>> tried_private_pairs;
        Pos pp_groups_seen=0,pp_groups_committed=0,pp_windows_attempted=0,
            pp_windows_committed=0,pp_recovered_pairs=0;
        // First preserve all v3.3c full-event commits, in identical order.
        // Only then attempt new partial rescues on events still unused.
        for(int pass=0;pass<(partial_enabled?2:1);++pass){
        for(const auto& q:todo){
            if(used[q.source_e]||used[q.target_e]){mark(pass,"USED_EVENT");continue;}
            const auto& se=deferred_events_[q.source_e];
            const auto& te=deferred_events_[q.target_e];
            const auto& src=se.rows[0];
            const auto tr=std::find_if(te.rows.begin(),te.rows.end(),[&](const DeferredRow& x){return x.read==q.b;});
            if(tr==te.rows.end()){mark(pass,"TARGET_ROW_MISSING");continue;}
            // v3.3f: TRUE PRIVATE -> PRIVATE *partial* reconciliation. Both
            // events are gap-only for all other reads; a collinear set of
            // non-overlapping windows can be grouped into an aligned block.
            // The unaligned prefix and suffix of each read remain private.
            if(pass==1 && te.is_private && private_private_windows){
                const auto key=std::make_pair(std::min(q.source_e,q.target_e),
                                              std::max(q.source_e,q.target_e));
                if(!tried_private_pairs.insert(key).second)continue;
                ++pp_groups_seen;
                const auto& first=deferred_events_[key.first];
                const auto& last=deferred_events_[key.second];
                if(first.rows.size()!=1 || last.rows.size()!=1 ||
                   !first.is_private || !last.is_private){mark(pass,"PP_EVENT_GEOMETRY");continue;}
                const auto fr=first.rows[0],lr=last.rows[0];
                if(fr.read==lr.read){mark(pass,"PP_SAME_READ");continue;}
                const Pos f_len=fr.to-fr.from,l_len=lr.to-lr.from;
                if(f_len<512 || l_len<512 ||
                   f_len>max_private || l_len>max_private){mark(pass,"PP_EVENT_OUTSIDE_CAP");continue;}
                // Moving a later read's prefix before the earlier event, or
                // the earlier read's suffix after the later event, is safe only
                // if neither read has intervening alignment events.
                bool order_conflict=false;
                for(std::size_t e=key.first+1;e<key.second && !order_conflict;++e)
                    for(const auto& row:deferred_events_[e].rows)
                        if(row.read==fr.read || row.read==lr.read){order_conflict=true;break;}
                if(order_conflict){mark(pass,"PP_ORDER_CROSSING");continue;}
                struct PairWindow {
                    Pos f0=0,f1=0,l0=0,l1=0,anchors=0,ordinal=0;
                    Pos paired=0,matches=0;
                    std::string fa,lb;
                };
                std::vector<PairWindow> windows;
                for(const auto& z:todo){
                    if(z.kind!="PRIVATE" ||
                       std::min(z.source_e,z.target_e)!=key.first ||
                       std::max(z.source_e,z.target_e)!=key.second)continue;
                    const bool forward=z.source_e==key.first;
                    const Pos f0=forward?z.source_lo:z.target_lo;
                    const Pos f1=forward?z.source_hi:z.target_hi;
                    const Pos l0=forward?z.target_lo:z.source_lo;
                    const Pos l1=forward?z.target_hi:z.source_hi;
                    if(f0<fr.from || f1>fr.to || f0>=f1 ||
                       l0<lr.from || l1>lr.to || l0>=l1)continue;
                    const Pos want=std::min({local_window,max_bases,f_len,l_len});
                    if(want<512)continue;
                    const auto centered=[&](Pos begin,Pos end,Pos a,Pos b){
                        const Pos center=a+(b-a)/2;
                        Pos from=(center>begin+want/2?center-want/2:begin);
                        if(from>end-want)from=end-want;
                        return from;
                    };
                    PairWindow w;
                    w.f0=centered(fr.from,fr.to,f0,f1);
                    w.f1=w.f0+want;
                    w.l0=centered(lr.from,lr.to,l0,l1);
                    w.l1=w.l0+want;
                    w.anchors=z.anchors;
                    w.ordinal=z.ordinal;
                    windows.push_back(std::move(w));
                }
                if(windows.empty()){mark(pass,"PP_NO_ANCHORED_WINDOWS");continue;}
                // Deterministic weighted-greedy collinearity. Only a window
                // which actually PASSES native alignment reserves its span;
                // a failed high-support hypothesis cannot mask a lower one.
                std::sort(windows.begin(),windows.end(),[](const PairWindow& a,const PairWindow& b){
                    if(a.anchors!=b.anchors)return a.anchors>b.anchors;
                    return a.ordinal<b.ordinal;
                });
                std::vector<PairWindow> chosen;
                for(auto w:windows){
                    if(chosen.size()>=max_pp_windows)break;
                    bool conflict=false;
                    for(const auto& old:chosen){
                        if(!((w.f1<=old.f0 && w.l1<=old.l0) ||
                             (old.f1<=w.f0 && old.l1<=w.l0))){conflict=true;break;}
                    }
                    if(conflict)continue;
                    ++attempts;
                    ++pp_windows_attempted;
                    try{
                        std::vector<native_msa::Sequence> dna={
                            {fasta_.reads()[fr.read].id,fasta_.slice(fr.read,w.f0,w.f1-w.f0,max_bases)},
                            {fasta_.reads()[lr.read].id,fasta_.slice(lr.read,w.l0,w.l1-w.l0,max_bases)}};
                        native_msa::Options opts;
                        opts.max_sequences=2;
                        opts.max_sequence_bases=static_cast<std::size_t>(max_bases);
                        opts.max_total_bases=static_cast<std::size_t>(2*max_bases);
                        const auto a=native_msa::align(dna,opts);
                        if(a.rows.size()!=2 || !a.columns ||
                           a.rows[0].id!=dna[0].id || a.rows[1].id!=dna[1].id ||
                           a.rows[0].bases.size()!=a.columns ||
                           a.rows[1].bases.size()!=a.columns)continue;
                        auto strip=[](const std::string& x){
                            std::string y;y.reserve(x.size());
                            for(char c:x)if(c!='-')y.push_back(c);
                            return y;
                        };
                        if(strip(a.rows[0].bases)!=dna[0].bases ||
                           strip(a.rows[1].bases)!=dna[1].bases)continue;
                        for(std::size_t i=0;i<a.columns;++i){
                            const char x=a.rows[0].bases[i],y=a.rows[1].bases[i];
                            if(x!='-'&&y!='-'){
                                ++w.paired;
                                if(x==y && x!='N')++w.matches;
                            }
                        }
                        const double paired_pct=100.0*static_cast<double>(w.paired)/
                            static_cast<double>(std::min(w.f1-w.f0,w.l1-w.l0));
                        const double identity_pct=w.paired?100.0*static_cast<double>(w.matches)/
                            static_cast<double>(w.paired):0.0;
                        if(paired_pct<65.0 || identity_pct+1e-8<100.0*v33_min_identity_)
                            continue;
                        w.fa=a.rows[0].bases;
                        w.lb=a.rows[1].bases;
                        chosen.push_back(std::move(w));
                    }catch(const std::exception& e){
                        std::cerr<<"HALIGN4_V33F_PRIVATE_PRIVATE\tordinal="<<w.ordinal
                                 <<"\tlocal_reject="<<e.what()<<'\n';
                    }
                }
                if(chosen.empty()){mark(pass,"PP_NO_NATIVE_PASS");continue;}
                std::sort(chosen.begin(),chosen.end(),[](const PairWindow& a,const PairWindow& b){
                    return a.f0<b.f0;
                });
                try{
                    std::vector<std::string> front(n),back(n);
                    const auto appendPrivate=[&](std::vector<std::string>& dst,
                                                 std::size_t r,Pos from,Pos to){
                        if(to<from)throw std::runtime_error("v3.3f reversed private interval");
                        const Pos len=to-from;
                        if(!len)return;
                        const std::string bases=fasta_.slice(r,from,len,max_private);
                        for(std::size_t k=0;k<n;++k){
                            if(k==r)dst[k]+=bases;
                            else dst[k].append(static_cast<std::size_t>(len),'-');
                        }
                    };
                    Pos fc=fr.from,lc=lr.from,pairs=0,matches=0,window_bases=0;
                    for(const auto& w:chosen){
                        if(w.f0<fc || w.l0<lc)
                            throw std::runtime_error("v3.3f nonmonotone accepted windows");
                        appendPrivate(front,fr.read,fc,w.f0);
                        appendPrivate(front,lr.read,lc,w.l0);
                        if(w.fa.size()!=w.lb.size())
                            throw std::runtime_error("v3.3f native aligned window widths disagree");
                        for(std::size_t k=0;k<n;++k){
                            if(k==fr.read)front[k]+=w.fa;
                            else if(k==lr.read)front[k]+=w.lb;
                            else front[k].append(w.fa.size(),'-');
                        }
                        fc=w.f1;lc=w.l1;
                        pairs+=w.paired;matches+=w.matches;
                        window_bases+=w.f1-w.f0;
                    }
                    appendPrivate(back,fr.read,fc,fr.to);
                    appendPrivate(back,lr.read,lc,lr.to);
                    const auto width_front=front[0].size();
                    const auto width_back=back[0].size();
                    if(!width_front || width_front+width_back>first.columns+last.columns)
                        throw std::runtime_error("v3.3f invalid replacement width");
                    for(std::size_t k=0;k<n;++k)
                        if(front[k].size()!=width_front || back[k].size()!=width_back)
                            throw std::runtime_error("v3.3f nonrectangular replacement");
                    auto strip=[](const std::string& x){
                        std::string y;y.reserve(x.size());
                        for(char c:x)if(c!='-')y.push_back(c);
                        return y;
                    };
                    if(strip(front[fr.read])+strip(back[fr.read])!=
                           fasta_.slice(fr.read,fr.from,f_len,max_private) ||
                       strip(front[lr.read])+strip(back[lr.read])!=
                           fasta_.slice(lr.read,lr.from,l_len,max_private))
                        throw std::runtime_error("v3.3f private event DNA mismatch");
                    for(std::size_t k=0;k<n;++k)
                        if(k!=fr.read && k!=lr.read &&
                           (front[k].find_first_not_of('-')!=std::string::npos ||
                            back[k].find_first_not_of('-')!=std::string::npos))
                            throw std::runtime_error("v3.3f polluted unrelated read");
                    if(!pairs || width_front+width_back!=first.columns+last.columns-pairs)
                        throw std::runtime_error("v3.3f inconsistent number of newly paired bases");
                    if(replacement.count(key.first) || replacement.count(key.second) ||
                       removed.count(key.first) || removed.count(key.second))
                        throw std::runtime_error("v3.3f event already staged");
                    if(!replacement.emplace(key.first,std::move(front)).second)
                        throw std::runtime_error("v3.3f first event already replaced");
                    try{
                        if(width_back){
                            if(!replacement.emplace(key.second,std::move(back)).second)
                                throw std::runtime_error("v3.3f second event already replaced");
                        }else removed.insert(key.second);
                    }catch(...){replacement.erase(key.first);throw;}
                    used[key.first]=used[key.second]=true;
                    ++commits;++partial_commits;++commit_private;++pp_groups_committed;
                    pp_windows_committed+=static_cast<Pos>(chosen.size());
                    pp_recovered_pairs+=pairs;
                    report<<q.ordinal<<'\t'<<fasta_.reads()[fr.read].id<<'\t'
                          <<fasta_.reads()[lr.read].id<<'\t'<<key.first<<'\t'<<key.second
                          <<"\tPRIVATE\t"<<q.anchors<<'\t'<<first.columns<<'\t'
                          <<last.columns<<'\t'<<width_front+width_back<<'\t'
                          <<(100.0*static_cast<double>(pairs)/window_bases)
                          <<'\t'<<(100.0*static_cast<double>(matches)/pairs)
                          <<"\tCOMMITTED_MULTI_WINDOW_PRIVATE_NATIVE_ABPOA\n";
                }catch(const std::exception& e){
                    std::cerr<<"HALIGN4_V33F_PRIVATE_PRIVATE\tgroup="<<key.first<<","<<key.second
                             <<"\tstaging_reject="<<e.what()<<'\n';
                    mark(pass,"PP_STAGING_REJECT");
                }
                continue;
            }
            const Pos sl=src.to-src.from,tl=tr->to-tr->from;
            // Keep the original whole-event v3.3c pass unchanged. In the
            // second pass, recover an anchored source slice against an anchored
            // ACCEPTED target slice, even if the enclosing target event is long.
            const bool partial=(sl>max_bases || tl>max_bases ||
                               te.columns>2*max_bases+65536) && !te.is_private;
            if(pass==0 && partial)continue;
            if(pass==1 && !partial){mark(pass,"NOT_PARTIAL");continue;}
            if(sl<512 || tl<512){mark(pass,"TOO_SHORT");continue;}
            if(!partial && (sl>max_bases || tl>max_bases ||
                            te.columns>2*max_bases+65536)){
                mark(pass,"WHOLE_EVENT_TOO_BIG");continue;
            }
            if(partial && (!partial_enabled || te.is_private ||
                           sl>max_private || te.columns>max_target_columns)){
                mark(pass,"PARTIAL_NOT_ELIGIBLE_OR_OVER_CAP");continue;
            }
            Pos chosen_from=src.from,chosen_to=src.to;
            Pos target_from=tr->from,target_to=tr->to;
            if(partial){
                const Pos want=std::min({local_window,max_bases,sl,tl});
                if(want<512){mark(pass,"WINDOW_TOO_SHORT");continue;}
                const auto centered=[&](Pos left,Pos right,Pos lo,Pos hi)->Pos{
                    const Pos middle=lo+(hi-lo)/2;
                    const Pos half=want/2;
                    Pos from=(middle>left+half?middle-half:left);
                    if(from>right-want)from=right-want;
                    return from;
                };
                chosen_from=centered(src.from,src.to,q.source_lo,q.source_hi);
                chosen_to=chosen_from+want;
                target_from=centered(tr->from,tr->to,q.target_lo,q.target_hi);
                target_to=target_from+want;
                if(chosen_from>=chosen_to || chosen_to>src.to ||
                   target_from>=target_to || target_to>tr->to){
                    mark(pass,"WINDOW_OUT_OF_BOUNDS");continue;
                }
            }
            const Pos chosen_length=chosen_to-chosen_from;
            const Pos target_length=target_to-target_from;
            // Moving a whole PRIVATE interval past an event containing its
            // read would reverse original DNA order. Such edits are forbidden.
            const auto lo=std::min(q.source_e,q.target_e),hi=std::max(q.source_e,q.target_e);
            bool crossing=false;
            for(auto e=lo+1;e<hi && !crossing;++e){
                for(const auto& row:deferred_events_[e].rows)
                    if(row.read==q.a || (te.is_private && row.read==q.b)){
                        crossing=true;break;
                    }
            }
            if(crossing){mark(pass,"ORDER_CROSSING");continue;}
            if(!te.is_private){
                for(const auto& row:te.rows)if(row.read==q.a)crossing=true;
            }
            if(crossing){mark(pass,"SOURCE_ALREADY_IN_TARGET");continue;}
            ++attempts;
            try{
                std::vector<native_msa::Sequence> dna={
                    {fasta_.reads()[q.a].id,fasta_.slice(q.a,chosen_from,chosen_length,max_bases)},
                    {fasta_.reads()[q.b].id,fasta_.slice(q.b,target_from,target_length,max_bases)}};
                native_msa::Options opts;
                opts.max_sequences=2;
                opts.max_sequence_bases=static_cast<std::size_t>(max_bases);
                opts.max_total_bases=static_cast<std::size_t>(2*max_bases);
                const auto aligned=native_msa::align(dna,opts);
                if(aligned.rows.size()!=2 || aligned.columns==0 ||
                   aligned.rows[0].id!=dna[0].id || aligned.rows[1].id!=dna[1].id ||
                   aligned.rows[0].bases.size()!=aligned.columns ||
                   aligned.rows[1].bases.size()!=aligned.columns)continue;
                Pos paired=0,matches=0;
                for(std::size_t c=0;c<aligned.columns;++c){
                    const char a=aligned.rows[0].bases[c],b=aligned.rows[1].bases[c];
                    if(a!='-' && b!='-'){
                        ++paired;
                        if(a==b && a!='N')++matches;
                    }
                }
                const double paired_pct=100.0*static_cast<double>(paired)/static_cast<double>(std::min(chosen_length,target_length));
                const double identity_pct=paired?100.0*static_cast<double>(matches)/static_cast<double>(paired):0.0;
                if(paired_pct<65.0 || identity_pct+1e-8<100.0*v33_min_identity_){
                    mark(pass,"LOCAL_IDENTITY_OR_COVERAGE");continue;
                }
                auto strip=[](const std::string& x){std::string y;for(char c:x)if(c!='-')y.push_back(c);return y;};
                if(strip(aligned.rows[0].bases)!=dna[0].bases ||
                   strip(aligned.rows[1].bases)!=dna[1].bases)continue;
                std::vector<std::string> newrows(n);
                std::size_t insertion=0,erasure=0;
                if(te.is_private){
                    insertion=lo;erasure=hi;
                    for(auto& row:newrows)row.assign(aligned.columns,'-');
                    newrows[q.a]=aligned.rows[0].bases;
                    newrows[q.b]=aligned.rows[1].bases;
                }else{
                    insertion=q.target_e;erasure=q.source_e;
                    std::vector<std::string> old(n);
                    for(std::size_t r=0;r<n;++r)old[r]=readOld(r,te);
                    // Map the selected target-base interval back into the
                    // multi-sequence ACCEPTED profile. Preserve all columns
                    // outside that interval without changing existing pairings.
                    std::size_t begin_col=0,end_col=old[q.b].size();
                    if(partial){
                        const Pos begin_base=target_from-tr->from;
                        const Pos end_base=target_to-tr->from;
                        Pos count=0;
                        bool found_begin=false,found_end=false;
                        for(std::size_t col=0;col<=old[q.b].size();++col){
                            if(!found_begin && count==begin_base){begin_col=col;found_begin=true;}
                            if(!found_end && count==end_base){end_col=col;found_end=true;break;}
                            if(col<old[q.b].size() && old[q.b][col]!='-')++count;
                        }
                        if(!found_begin || !found_end || end_col<=begin_col){
                            mark(pass,"PROFILE_CURSOR");continue;
                        }
                    }
                    if(old[q.a].find_first_not_of('-')!=std::string::npos)
                        throw std::runtime_error("v3.3e target profile already contains source residues");
                    const std::string existing_target=old[q.b].substr(begin_col,end_col-begin_col);
                    if(strip(existing_target)!=dna[1].bases){
                        mark(pass,"PROFILE_TARGET_MISMATCH");continue;
                    }
                    std::size_t pp=0;
                    for(std::size_t col=0;col<existing_target.size();++col){
                        if(existing_target[col]!='-'){
                            while(pp<aligned.columns && aligned.rows[1].bases[pp]=='-'){
                                for(std::size_t r=0;r<n;++r)newrows[r].push_back('-');
                                newrows[q.a].back()=aligned.rows[0].bases[pp];
                                ++pp;
                            }
                            if(pp>=aligned.columns || aligned.rows[1].bases[pp]!=existing_target[col])
                                throw std::runtime_error("v3.3c profile anchor mismatch");
                            for(std::size_t r=0;r<n;++r)newrows[r].push_back(old[r][begin_col+col]);
                            newrows[q.a].back()=aligned.rows[0].bases[pp++];
                        }else{
                            for(std::size_t r=0;r<n;++r)newrows[r].push_back(old[r][begin_col+col]);
                            newrows[q.a].back()='-';
                        }
                    }
                    while(pp<aligned.columns){
                        if(aligned.rows[1].bases[pp]!='-')
                            throw std::runtime_error("v3.3c unconsumed target base");
                        for(std::size_t r=0;r<n;++r)newrows[r].push_back('-');
                        newrows[q.a].back()=aligned.rows[0].bases[pp++];
                    }
                    if(strip(newrows[q.a])!=dna[0].bases)continue;
                    if(partial){
                        for(std::size_t r=0;r<n;++r)
                            newrows[r]=old[r].substr(0,begin_col)+newrows[r]+old[r].substr(end_col);
                    }
                    for(std::size_t r=0;r<n;++r){
                        if(r==q.a)continue;
                        if(strip(newrows[r])!=strip(old[r]))
                            throw std::runtime_error("v3.3c changed existing accepted participant DNA");
                    }
                }
                // v3.3d: split a long PRIVATE event at an anchored interior.
                // The private event contains no cross-read homology, so its
                // unaligned flanks can be moved to either side of the target
                // event without breaking an existing pairwise correspondence.
                // The intervening read-order check above is mandatory.
                std::vector<std::string> source_remainder;
                if(partial){
                    const Pos prefix_len=chosen_from-src.from;
                    const Pos suffix_len=src.to-chosen_to;
                    const bool source_before=(q.source_e<q.target_e);
                    const Pos held_len=source_before?prefix_len:suffix_len;
                    const Pos displaced_len=source_before?suffix_len:prefix_len;
                    const Pos held_from=source_before?src.from:chosen_to;
                    const Pos displaced_from=source_before?chosen_to:src.from;
                    if(held_len){
                        source_remainder.assign(n,std::string(static_cast<std::size_t>(held_len),'-'));
                        source_remainder[q.a]=fasta_.slice(q.a,held_from,held_len,max_private);
                    }
                    if(displaced_len){
                        const std::string displaced=fasta_.slice(q.a,displaced_from,displaced_len,max_private);
                        const std::size_t gap_count=static_cast<std::size_t>(displaced_len);
                        for(std::size_t r=0;r<n;++r){
                            const std::string block=(r==q.a?displaced:std::string(gap_count,'-'));
                            if(source_before)newrows[r].append(block);
                            else newrows[r].insert(0,block);
                        }
                    }
                    // Each original source base now appears exactly once:
                    // held flank + aligned interior + displaced flank.
                    const auto& moved=aligned.rows[0].bases;
                    if(strip(moved)!=dna[0].bases ||
                       held_len+chosen_length+displaced_len!=sl)
                        throw std::runtime_error("v3.3d private split did not partition source DNA");
                }
                const auto newcols=newrows[0].size();
                if(newcols==0)continue;
                for(const auto& row:newrows)if(row.size()!=newcols)
                    throw std::runtime_error("v3.3c replacement row width mismatch");
                if(partial){
                    replacement.emplace(q.target_e,std::move(newrows));
                    if(source_remainder.empty())removed.insert(q.source_e);
                    else replacement.emplace(q.source_e,std::move(source_remainder));
                    ++partial_commits;
                }else{
                    replacement.emplace(insertion,std::move(newrows));
                    removed.insert(erasure);
                }
                used[q.source_e]=used[q.target_e]=true;
                ++commits;
                if(te.is_private)++commit_private;else ++commit_accepted;
                report<<q.ordinal<<'\t'<<fasta_.reads()[q.a].id<<'\t'
                      <<fasta_.reads()[q.b].id<<'\t'<<q.source_e<<'\t'<<q.target_e<<'\t'
                      <<q.kind<<'\t'<<q.anchors<<'\t'<<se.columns<<'\t'<<te.columns
                      <<'\t'<<newcols<<'\t'<<paired_pct<<'\t'<<identity_pct
                      <<(partial?"\tCOMMITTED_PARTIAL_PRIVATE_NATIVE_ABPOA":"\tCOMMITTED_FULL_SPAN_NATIVE_ABPOA")
                      <<'\n';
            }catch(const std::exception& e){
                std::cerr<<"HALIGN4_V33C_RECONCILE\tordinal="<<q.ordinal
                         <<"\tlocal_reject="<<e.what()<<'\n';
            }
        }
        } // final v3.3d partial pass (if enabled)
        for(auto& in:original)in.close();
        if(commits){
            // Transactional rewrite within Stage's private temporary directory.
            // If validation/publication fails, its destructor removes the temp
            // files and no new user-facing FASTA is linked into place.
            std::vector<std::ifstream> old(n);
            std::vector<std::ofstream> newer(n);
            for(std::size_t r=0;r<n;++r){
                const auto path=dir_/("read_"+std::to_string(r)+".raw");
                old[r].open(path,std::ios::binary);
                newer[r].open(dir_/("read_"+std::to_string(r)+".v33c"),std::ios::binary|std::ios::trunc);
                if(!old[r]||!newer[r])throw std::runtime_error("v3.3c spool staging failed");
            }
            Pos newwidth=0;
            std::string buffer(static_cast<std::size_t>(COPY_CHUNK),'\0');
            for(std::size_t e=0;e<deferred_events_.size();++e){
                const auto& ev=deferred_events_[e];
                if(removed.count(e))continue;
                const auto repl=replacement.find(e);
                if(repl!=replacement.end()){
                    const auto& rows=repl->second;
                    for(std::size_t r=0;r<n;++r){
                        newer[r].write(rows[r].data(),static_cast<std::streamsize>(rows[r].size()));
                    }
                    newwidth+=static_cast<Pos>(rows[0].size());
                }else{
                    for(std::size_t r=0;r<n;++r){
                        old[r].clear();old[r].seekg(static_cast<std::streamoff>(ev.column_begin));
                        Pos rem=ev.columns;
                        while(rem){
                            const auto take=static_cast<std::size_t>(std::min<Pos>(COPY_CHUNK,rem));
                            old[r].read(buffer.data(),static_cast<std::streamsize>(take));
                            if(old[r].gcount()!=static_cast<std::streamsize>(take))
                                throw std::runtime_error("v3.3c original spool truncated");
                            newer[r].write(buffer.data(),static_cast<std::streamsize>(take));
                            rem-=take;
                        }
                    }
                    newwidth+=ev.columns;
                }
            }
            for(std::size_t r=0;r<n;++r){
                newer[r].flush();newer[r].close();old[r].close();
                const auto tmp=dir_/("read_"+std::to_string(r)+".v33c");
                if(!newer[r] || fs::file_size(tmp)!=newwidth)
                    throw std::runtime_error("v3.3c repaired row width mismatch");
                fs::rename(tmp,dir_/("read_"+std::to_string(r)+".raw"));
            }
            width_=newwidth;
        }
        // v3.3i AFTER all v3.3f event reconstructions. Candidate alignments
        // propose ADDITIVE links between existing profile columns. The DAG
        // merge preserves existing co-column residue sets as indivisible nodes;
        // Kahn sorting enforces the original order along every read. A cycle
        // rejects the whole candidate, rather than replacing old homologies.
        if(profile_dag_enabled){
            Pos tried=0,passed_native=0,dag_committed=0,links_committed=0,
                pairs_recovered=0,cycles=0,occupancy_conflicts=0,dag_checks=0;
            Pos probes_aligned=0,probes_native_pass=0,probes_rescued=0;
            Pos k_tried=0,k_native_pass=0,k_committed=0,k_merged=0,
                k_new_pairs=0,k_cycles=0,k_occupancy_conflicts=0,k_dag_checks=0;
            Pos k_probes_aligned=0,k_probes_native_pass=0,k_chosen_noncentral=0;
            Pos first_pass_columns=width_;
            Pos v33l_committed=0,v33l_added_pairs=0,v33l_merges=0;
            // Debug only, no influence on proposal ranking or DAG decisions.
            const bool trace_stages = [](){
                const char* v=std::getenv("HALIGN4_V33K_TRACE_STAGES");
                return v && std::string(v)=="1";
            }();
            if(trace_stages)
                std::cerr<<"H4TRACE stage=AFTER_V33F columns="<<width_
                         <<" reads="<<n<<"\n";
            std::map<std::string,Pos> reasons,k_reasons;
            std::ofstream v33i(dir_/"v33iprofile.tsv",std::ios::binary|std::ios::trunc);
            if(!v33i)throw std::runtime_error("v3.3i cannot create edit journal");
            v33i<<"# HALIGN4_V33I_PROFILE_DAG POST_V33F ADDITIVE NATIVE_MSA_EDITS\n"
                 <<"ordinal\tsource_read\ttarget_read\tnative_pairs\tmerged_columns"
                   "\tnew_residue_pairs\told_columns\tnew_columns\tstatus\n";
            std::ofstream v33l_log;
            if(v33l_anchor_batch){
                v33l_log.open(dir_/"v33lanchor.tsv",std::ios::binary|std::ios::trunc);
                if(!v33l_log)throw std::runtime_error("v3.3L cannot open anchor journal");
                v33l_log<<"# HALIGN4_V33L_ANCHOR_BATCH OPT_IN EXACT_SEEDS NO_ORACLE\n"
                         <<"target_event\tparticipants\tlinks\taccepted\treason"
                           "\told_columns\tnew_columns\tmerged_columns\tnew_pairs\n";
            }
            // Input-size guard avoids allocating large in-memory DAGs on
            // machines that run the original out-of-core pipeline.
            if(width_>profile_max_columns || width_>=std::numeric_limits<profile_dag::Col>::max()){
                reasons["WIDTH_OUTSIDE_CAP"]++;
                if(v33l_anchor_batch)
                    std::cerr<<"HALIGN4_V33L_ANCHOR_BATCH\tstatus=SKIP_PROFILE_CAP\tcolumns="<<width_<<"\n";
            }else{
                std::vector<std::string> rows(n);
                for(std::size_t r=0;r<n;++r){
                    std::ifstream in(dir_/("read_"+std::to_string(r)+".raw"),std::ios::binary);
                    if(!in)throw std::runtime_error("v3.3i cannot read v3.3f profile");
                    rows[r].resize(static_cast<std::size_t>(width_));
                    in.read(rows[r].data(),static_cast<std::streamsize>(rows[r].size()));
                    if(in.gcount()!=static_cast<std::streamsize>(rows[r].size()))
                        throw std::runtime_error("v3.3i truncated profile row");
                }
                const auto makeMap=[&](const std::vector<std::string>& candidate_rows){
                    std::vector<std::vector<profile_dag::Col>> map(n);
                    for(std::size_t r=0;r<n;++r){
                        map[r].reserve(static_cast<std::size_t>(fasta_.reads()[r].bases));
                        for(std::size_t c=0;c<candidate_rows[r].size();++c)
                            if(candidate_rows[r][c]!='-')map[r].push_back(static_cast<profile_dag::Col>(c));
                        if(map[r].size()!=fasta_.reads()[r].bases)
                            throw std::runtime_error("v3.3i input profile DNA/base count mismatch");
                    }
                    return map;
                };
                auto columnOf=makeMap(rows);
                const auto centered=[&](Pos left,Pos right,Pos lo,Pos hi,Pos size){
                    const Pos mid=lo+(hi-lo)/2;
                    Pos from=mid>left+size/2?mid-size/2:left;
                    if(from>right-size)from=right-size;
                    return from;
                };
                for(int phase=0;phase<(profile_additive_sweep?2:1);++phase){
                    const bool k_phase=(phase==1);
                    if(trace_stages)
                        std::cerr<<"H4TRACE stage=PHASE_START phase="<<(k_phase?"K_NONCENTRAL":"I_CENTER")
                                 <<" columns="<<width_<<"\n";
                    auto& phase_tried=k_phase?k_tried:tried;
                    auto& phase_native_pass=k_phase?k_native_pass:passed_native;
                    auto& phase_committed=k_phase?k_committed:dag_committed;
                    auto& phase_merged=k_phase?k_merged:links_committed;
                    auto& phase_new_pairs=k_phase?k_new_pairs:pairs_recovered;
                    auto& phase_cycles=k_phase?k_cycles:cycles;
                    auto& phase_occupancy=k_phase?k_occupancy_conflicts:occupancy_conflicts;
                    auto& phase_dag_checks=k_phase?k_dag_checks:dag_checks;
                    auto& phase_probes_aligned=k_phase?k_probes_aligned:probes_aligned;
                    auto& phase_probes_pass=k_phase?k_probes_native_pass:probes_native_pass;
                    auto& phase_reasons=k_phase?k_reasons:reasons;
                    const Pos attempt_cap=k_phase?k_max_attempts:profile_max_attempts;
                    const Pos dag_cap=k_phase?k_max_dag_checks:profile_max_dag_checks;
                for(const auto& q:todo){
                    if(phase_tried>=attempt_cap || phase_dag_checks>=dag_cap)break;
                    // The target of this experiment is specifically the
                    // v3.3f USED_EVENT limitation, not a replacement of its
                    // existing full/partial event choices.
                    if(!used[q.source_e] && !used[q.target_e]){
                        if(trace_stages)
                            std::cerr<<"H4TRACE stage=SKIP phase="<<(k_phase?"K":"I")
                                     <<" ordinal="<<q.ordinal<<" reason=NOT_USED_EVENT\n";
                        continue;
                    }
                    const auto& se=deferred_events_[q.source_e];
                    const auto& te=deferred_events_[q.target_e];
                    const auto& sr=se.rows[0];
                    const auto tr=std::find_if(te.rows.begin(),te.rows.end(),
                        [&](const DeferredRow& x){return x.read==q.b;});
                    if(tr==te.rows.end()){
                        if(trace_stages)
                            std::cerr<<"H4TRACE stage=SKIP phase="<<(k_phase?"K":"I")
                                     <<" ordinal="<<q.ordinal<<" reason=TARGET_ROW_ABSENT\n";
                        continue;
                    }
                    const Pos len=std::min({profile_window,sr.to-sr.from,tr->to-tr->from});
                    if(len<512){
                        if(trace_stages)
                            std::cerr<<"H4TRACE stage=SKIP phase="<<(k_phase?"K":"I")
                                     <<" ordinal="<<q.ordinal<<" len="<<len
                                     <<" reason=WINDOW_BELOW_512\n";
                        continue;
                    }
                    ++phase_tried;
                    if(trace_stages)
                        std::cerr<<"H4TRACE stage=PROPOSAL phase="<<(k_phase?"K":"I")
                                 <<" ordinal="<<q.ordinal<<" a="<<q.a<<" b="<<q.b
                                 <<" source_event="<<q.source_e<<" target_event="<<q.target_e
                                 <<" from_a="<<sr.from<<" to_a="<<sr.to
                                 <<" from_b="<<tr->from<<" to_b="<<tr->to
                                 <<" source_lo="<<q.source_lo<<" source_hi="<<q.source_hi
                                 <<" target_lo="<<q.target_lo<<" target_hi="<<q.target_hi
                                 <<" window="<<len<<" profile_columns="<<width_<<"\n";
                    try{
                        // Quantiles progress together on both proposed spans:
                        // the proposal's source/target geometry is retained.
                        // The old center is always considered, so sweeping
                        // cannot eliminate a previously considered window.
                        const auto quantileFrom=[&](Pos left,Pos right,Pos lo,Pos hi,
                                                   Pos size,Pos numerator,Pos denominator){
                            const Pos pivot=lo+(hi-lo)*numerator/denominator;
                            Pos from=pivot>left+size/2?pivot-size/2:left;
                            if(from>right-size)from=right-size;
                            return from;
                        };
                        const Pos fractions3[]={2,1,3};
                        const Pos fractions5[]={4,2,6,1,7};
                        const Pos second3[]={1,3};       // 25%, 75%
                        const Pos second5[]={2,6,1,7}; // 25%, 75%, 12.5%, 87.5%
                        const Pos* fractions=k_phase?
                            (profile_probe_count==5?second5:second3):
                            (profile_probe_count==5?fractions5:fractions3);
                        const Pos denom=(profile_probe_count==5?8:4);
                        const std::size_t total_probes=k_phase?
                            (profile_probe_count==5?4u:2u):
                            (profile_probe_sweep?static_cast<std::size_t>(profile_probe_count):1u);
                        std::set<std::pair<Pos,Pos>> probed;
                        std::vector<std::pair<profile_dag::Col,profile_dag::Col>> links;
                        Pos paired=0,best_links=0;
                        Pos trace_best_a=0,trace_best_b=0;
                        bool had_native_pass=false,best_was_center=false;
                        for(std::size_t probe=0;probe<total_probes;++probe){
                            // The center-only path has identical coordinates
                            // to the original v3.3i implementation.
                            const Pos num=(k_phase||profile_probe_sweep)?fractions[probe]:1;
                            const Pos den=(k_phase||profile_probe_sweep)?denom:2;
                            const Pos from_a=(k_phase||profile_probe_sweep)?
                                quantileFrom(sr.from,sr.to,q.source_lo,q.source_hi,len,num,den):
                                centered(sr.from,sr.to,q.source_lo,q.source_hi,len);
                            const Pos from_b=(k_phase||profile_probe_sweep)?
                                quantileFrom(tr->from,tr->to,q.target_lo,q.target_hi,len,num,den):
                                centered(tr->from,tr->to,q.target_lo,q.target_hi,len);
                            // A clamped flank that lands on the original
                            // center is not a genuinely new v3.3k probe.
                            if(k_phase &&
                               from_a==centered(sr.from,sr.to,q.source_lo,q.source_hi,len) &&
                               from_b==centered(tr->from,tr->to,q.target_lo,q.target_hi,len))
                                continue;
                            if(from_a+len>fasta_.reads()[q.a].bases ||
                               from_b+len>fasta_.reads()[q.b].bases)continue;
                            if(!probed.emplace(from_a,from_b).second)continue;
                            ++phase_probes_aligned;
                            if(trace_stages)
                                std::cerr<<"H4TRACE stage=PROBE_BEGIN phase="<<(k_phase?"K":"I")
                                         <<" ordinal="<<q.ordinal<<" probe="<<probe
                                         <<" from_a="<<from_a<<" from_b="<<from_b
                                         <<" length="<<len<<"\n";
                            std::vector<native_msa::Sequence> dna={
                                {fasta_.reads()[q.a].id,fasta_.slice(q.a,from_a,len,len)},
                                {fasta_.reads()[q.b].id,fasta_.slice(q.b,from_b,len,len)}};
                            native_msa::Options opts;
                            opts.max_sequences=2;
                            opts.max_sequence_bases=static_cast<std::size_t>(len);
                            opts.max_total_bases=static_cast<std::size_t>(2*len);
                            const auto a=native_msa::align(dna,opts);
                            if(a.rows.size()!=2 || !a.columns ||
                               a.rows[0].id!=dna[0].id || a.rows[1].id!=dna[1].id ||
                               a.rows[0].bases.size()!=a.columns ||
                               a.rows[1].bases.size()!=a.columns){phase_reasons["NATIVE_SHAPE"]++;continue;}
                            const auto ungap=[](const std::string& x){
                                std::string result;result.reserve(x.size());
                                for(char c:x)if(c!='-')result.push_back(c);
                                return result;
                            };
                            if(ungap(a.rows[0].bases)!=dna[0].bases ||
                               ungap(a.rows[1].bases)!=dna[1].bases){
                                phase_reasons["NATIVE_DNA_CHANGED"]++;continue;
                            }
                            Pos pos_a=from_a,pos_b=from_b,local_paired=0,matches=0;
                            if(trace_stages)
                                std::cerr<<"H4TRACE stage=NATIVE_ALIGNMENT phase="<<(k_phase?"K":"I")
                                         <<" ordinal="<<q.ordinal<<" probe="<<probe
                                         <<" A="<<a.rows[0].bases.substr(0,64)
                                         <<" B="<<a.rows[1].bases.substr(0,64)<<"\n";
                            std::vector<std::pair<profile_dag::Col,profile_dag::Col>> local_links;
                            for(std::size_t j=0;j<a.columns;++j){
                                const char ca=a.rows[0].bases[j],cb=a.rows[1].bases[j];
                                if(ca!='-' && cb!='-'){
                                    ++local_paired;
                                    if(ca==cb && ca!='N')++matches;
                                    const auto col_a=columnOf[q.a][static_cast<std::size_t>(pos_a)];
                                    const auto col_b=columnOf[q.b][static_cast<std::size_t>(pos_b)];
                                    if(col_a!=col_b){
                                        bool overlap=false;
                                        for(std::size_t r=0;r<n;++r)
                                            if(rows[r][col_a]!='-' && rows[r][col_b]!='-'){
                                                overlap=true;break;
                                            }
                                        if(!overlap)local_links.emplace_back(col_a,col_b);
                                    }
                                }
                                if(ca!='-')++pos_a;
                                if(cb!='-')++pos_b;
                            }
                            if(pos_a!=from_a+len || pos_b!=from_b+len){
                                phase_reasons["NATIVE_DNA_SPAN"]++;continue;
                            }
                            if(trace_stages)
                                std::cerr<<"H4TRACE stage=PROBE_RESULT phase="<<(k_phase?"K":"I")
                                         <<" ordinal="<<q.ordinal<<" probe="<<probe
                                         <<" paired="<<local_paired<<" matches="<<matches
                                         <<" native_columns="<<a.columns
                                         <<" novel_links="<<local_links.size()
                                         <<" native_identity="
                                         <<(local_paired?static_cast<double>(matches)/local_paired:0.0)
                                         <<" required_identity="<<v33_min_identity_<<"\n";
                            if(local_paired*100<len*65 || !local_paired ||
                               static_cast<double>(matches)/local_paired+1e-8<v33_min_identity_){
                                phase_reasons["NATIVE_IDENTITY"]++;continue;
                            }
                            ++phase_probes_pass;
                            had_native_pass=true;
                            // Prefer maximal unoccupied links, then identities;
                            // no FMAlign2/MAFFT information is used here.
                            if(local_links.size()>best_links){
                                best_links=static_cast<Pos>(local_links.size());
                                trace_best_a=from_a;
                                trace_best_b=from_b;
                                paired=local_paired;
                                links=std::move(local_links);
                                best_was_center=(num*2==den);
                            }
                        }
                        if(!had_native_pass)continue;
                        ++phase_native_pass;
                        if(trace_stages){
                            std::cerr<<"H4TRACE stage=SELECT phase="<<(k_phase?"K":"I")
                                     <<" ordinal="<<q.ordinal
                                     <<" best_a="<<trace_best_a<<" best_b="<<trace_best_b
                                     <<" links="<<links.size()<<" native_pairs="<<paired
                                     <<" gate="<<(links.size()>=128?"DAG":"TOO_FEW_NEW_LINKS")
                                     <<"\n";
                            for(std::size_t di=0;di<links.size() && di<3;++di)
                                std::cerr<<"H4TRACE stage=LINK_SAMPLE phase="<<(k_phase?"K":"I")
                                         <<" ordinal="<<q.ordinal<<" i="<<di
                                         <<" col_a="<<links[di].first
                                         <<" col_b="<<links[di].second<<"\n";
                        }
                        if(links.size()<128){phase_reasons["TOO_FEW_NEW_LINKS"]++;continue;}
                        if(profile_probe_sweep && !best_was_center)++probes_rescued;
                        if(k_phase)++k_chosen_noncentral;
                        ++phase_dag_checks;
                        auto merged=profile_dag::reconcile(
                            rows,links,static_cast<std::size_t>(profile_max_columns));
                        // If a long candidate creates a global cycle, test up
                        // to three disjoint 256-link subwindows. This keeps
                        // rescues local without weakening the cycle invariant.
                        if(!merged.accepted && merged.reason=="PRECEDENCE_CYCLE" &&
                           links.size()>=512){
                            const std::size_t width=256;
                            const std::size_t starts[]={0,(links.size()-width)/2,links.size()-width};
                            for(const auto start:starts){
                                if(phase_dag_checks>=dag_cap)break;
                                const std::vector<std::pair<profile_dag::Col,profile_dag::Col>> subset(
                                    links.begin()+start,links.begin()+start+width);
                                ++phase_dag_checks;
                                auto attempt=profile_dag::reconcile(
                                    rows,subset,static_cast<std::size_t>(profile_max_columns));
                                if(attempt.accepted){merged=std::move(attempt);break;}
                            }
                        }
                        if(trace_stages)
                            std::cerr<<"H4TRACE stage=DAG_RESULT phase="<<(k_phase?"K":"I")
                                     <<" ordinal="<<q.ordinal
                                     <<" accepted="<<(merged.accepted?1:0)
                                     <<" reason="<<merged.reason
                                     <<" merges="<<merged.merged_columns
                                     <<" added_pairs="<<merged.added_residue_pairs
                                     <<"\n";
                        if(!merged.accepted){
                            ++phase_reasons[merged.reason];
                            if(merged.reason=="PRECEDENCE_CYCLE")++phase_cycles;
                            if(merged.reason=="ROW_OCCUPANCY_CONFLICT")++phase_occupancy;
                            continue;
                        }
                        // Validate coordinate maps BEFORE mutating the
                        // accepted profile, so a failed candidate cannot
                        // leave the staged width inconsistent.
                        auto nextMap=makeMap(merged.rows);
                        const auto old_width=width_;
                        rows=std::move(merged.rows);
                        columnOf=std::move(nextMap);
                        width_=static_cast<Pos>(rows[0].size());
                        if(trace_stages)
                            std::cerr<<"H4TRACE stage=COMMIT phase="<<(k_phase?"K":"I")
                                     <<" ordinal="<<q.ordinal
                                     <<" before="<<old_width<<" after="<<width_
                                     <<" merged_columns="<<merged.merged_columns
                                     <<" added_pairs="<<merged.added_residue_pairs
                                     <<"\n";
                        ++phase_committed;
                        phase_merged+=merged.merged_columns;
                        phase_new_pairs+=merged.added_residue_pairs;
                        v33i<<q.ordinal<<'\t'<<fasta_.reads()[q.a].id<<'\t'
                            <<fasta_.reads()[q.b].id<<'\t'<<paired<<'\t'
                            <<merged.merged_columns<<'\t'<<merged.added_residue_pairs
                            <<'\t'<<old_width<<'\t'<<width_
                            <<(k_phase?"\tCOMMITTED_V33K_ADDITIVE\n":"\tCOMMITTED_PROFILE_DAG\n");
                    }catch(const std::exception& e){
                        ++phase_reasons["NATIVE_ERROR"];
                        std::cerr<<(k_phase?"HALIGN4_V33K_ADDITIVE_SWEEP":"HALIGN4_V33I_PROFILE_DAG")
                                 <<"\tordinal="<<q.ordinal
                                 <<"\tlocal_reject="<<e.what()<<'\n';
                    }
                }
                if(trace_stages)
                    std::cerr<<"H4TRACE stage=PHASE_END phase="<<(k_phase?"K":"I")
                             <<" columns="<<width_
                             <<" attempts="<<phase_tried
                             <<" committed="<<phase_committed
                             <<" new_pairs="<<phase_new_pairs<<"\n";
                if(!k_phase)first_pass_columns=width_;
                } // center v3.3i pass, then optional non-central v3.3k pass
                // v3.3L experimental anchor-only batch rescue. Do NOT infer
                // matches in the intervals between exact k-mers. Multiple
                // PRIVATE participants may connect to the same target profile
                // in one DAG call; failed multiway batches are rejected whole.
                // No FMAlign2, MAFFT, benchmark truth or raw coordinates fixed
                // to a particular organism are used for candidate decisions.
                if(v33l_anchor_batch){
                    struct LCandidate {
                        std::size_t a=0,b=0,target_event=0;
                        v33l_anchor::Bounds bounds;
                        const char* kind="";
                    };
                    Pos candidates_considered=0,candidates_supported=0,
                        batches_attempted=0,overlap_rejected=0,unanchored=0;
                    std::map<std::size_t,std::vector<LCandidate>> grouped;
                    // The v3.2 proposals already contain native homology
                    // evidence for both PRIVATE->ACCEPTED and PRIVATE->PRIVATE.
                    for(const auto& q:todo){
                        if(candidates_considered>=v33l_max_candidates/2)break;
                        const auto& se=deferred_events_[q.source_e];
                        const auto& te=deferred_events_[q.target_e];
                        if(!se.is_private || se.rows.size()!=1)continue;
                        auto tr=std::find_if(te.rows.begin(),te.rows.end(),
                            [&](const DeferredRow& x){return x.read==q.b;});
                        if(tr==te.rows.end())continue;
                        if(q.source_lo>=q.source_hi || q.target_lo>=q.target_hi)continue;
                        if(q.source_hi-q.source_lo>65536 || q.target_hi-q.target_lo>65536)continue;
                        grouped[q.target_e].push_back({q.a,q.b,q.target_e,
                            {q.source_lo,q.source_hi,q.target_lo,q.target_hi},
                            te.is_private?"PP":"PA"});
                        ++candidates_considered;
                    }
                    // Supplement the existing proposed events with PRIVATE /
                    // PRIVATE intervals of unequal length sharing the SAME
                    // adjacent accepted-reference flanks. This evidence was
                    // absent from the old equal-window probe planner.
                    using FlankKey=std::tuple<Pos,Pos,Pos>;
                    std::map<FlankKey,std::vector<std::size_t>> private_flanks;
                    std::vector<std::vector<std::size_t>> by_read(n);
                    for(std::size_t e=0;e<deferred_events_.size();++e)
                        for(const auto& er:deferred_events_[e].rows)
                            if(er.to>er.from)by_read[er.read].push_back(e);
                    for(std::size_t r=0;r<n;++r){
                        const auto& evs=by_read[r];
                        for(std::size_t i=1;i+1<evs.size();++i){
                            const auto& cur=deferred_events_[evs[i]];
                            const auto& left=deferred_events_[evs[i-1]];
                            const auto& right=deferred_events_[evs[i+1]];
                            if(!cur.is_private || left.is_private || right.is_private ||
                               cur.rows.size()!=1 || left.reference_to>right.reference_from)
                                continue;
                            const auto& pr=cur.rows[0];
                            if(pr.to-pr.from<128 || pr.to-pr.from>65536)continue;
                            private_flanks[{cur.window,left.reference_to,right.reference_from}].push_back(evs[i]);
                        }
                    }
                    std::set<std::tuple<std::size_t,std::size_t,std::size_t,std::size_t>> seen_pp;
                    for(const auto& entry:private_flanks){
                        const auto& events=entry.second;
                        for(std::size_t i=0;i<events.size();++i)
                            for(std::size_t j=i+1;j<events.size();++j){
                                if(candidates_considered>=v33l_max_candidates)break;
                                std::size_t a_e=events[i],b_e=events[j];
                                const auto& ar=deferred_events_[a_e].rows[0];
                                const auto& br=deferred_events_[b_e].rows[0];
                                if(ar.read==br.read)continue;
                                if(ar.to-ar.from>br.to-br.from){
                                    std::swap(a_e,b_e);
                                }
                                const auto& sr=deferred_events_[a_e].rows[0];
                                const auto& tr=deferred_events_[b_e].rows[0];
                                if(!seen_pp.emplace(sr.read,tr.read,a_e,b_e).second)continue;
                                grouped[b_e].push_back({sr.read,tr.read,b_e,
                                    {sr.from,sr.to,tr.from,tr.to},"PP_FLANK"});
                                ++candidates_considered;
                            }
                    }
                    Pos total_bases=0;
                    for(const auto& read:fasta_.reads())total_bases+=read.bases;
                    // Fail closed on unusually large inputs rather than
                    // consuming unbounded RAM for global uniqueness checks.
                    if(total_bases>64000000){
                        std::cerr<<"HALIGN4_V33L_ANCHOR_BATCH"
                                 <<"\tstatus=SKIP_RAW_INPUT_CAP\ttotal_bases="<<total_bases<<"\n";
                    }else{
                        std::vector<std::string> raw(n);
                        for(std::size_t r=0;r<n;++r)
                            raw[r]=fasta_.slice(r,0,fasta_.reads()[r].bases,1ULL<<26);
                        // Do not exceed 16 simultaneous DAG checks. Each check
                        // still validates the full read-order partial DAG.
                        for(const auto& grp:grouped){
                            if(batches_attempted>=v33l_max_batches)break;
                            std::set<std::pair<profile_dag::Col,profile_dag::Col>> batch;
                            Pos group_supported=0;
                            for(const auto& q:grp.second){
                                const auto anchors=v33l_anchor::unique_chain(raw[q.a],raw[q.b],q.bounds,128);
                                if(anchors.size()<5){++unanchored;continue;}
                                std::set<std::pair<profile_dag::Col,profile_dag::Col>> candidate_links;
                                bool conflict=false;
                                for(const auto& anchor:anchors){
                                    for(std::size_t k=0;k<31;++k){
                                        const auto ca=columnOf[q.a][static_cast<std::size_t>(anchor.a+k)];
                                        const auto cb=columnOf[q.b][static_cast<std::size_t>(anchor.b+k)];
                                        if(ca==cb)continue;
                                        for(std::size_t r=0;r<n;++r){
                                            if(rows[r][ca]!='-' && rows[r][cb]!='-'){
                                                conflict=true;break;
                                            }
                                        }
                                        if(conflict)break;
                                        candidate_links.emplace(ca,cb);
                                    }
                                    if(conflict)break;
                                }
                                if(conflict){++overlap_rejected;continue;}
                                if(candidate_links.size()<128){++unanchored;continue;}
                                ++group_supported;
                                batch.insert(candidate_links.begin(),candidate_links.end());
                            }
                            candidates_supported+=group_supported;
                            if(batch.size()<128 || batch.size()>16000){
                                v33l_log<<grp.first<<'\t'<<group_supported<<'\t'<<batch.size()
                                         <<"\t0\tOUTSIDE_LINK_BUDGET\t"<<width_<<'\t'<<width_
                                         <<"\t0\t0\n";
                                continue;
                            }
                            ++batches_attempted;
                            const std::vector<std::pair<profile_dag::Col,profile_dag::Col>> links(batch.begin(),batch.end());
                            auto merged=profile_dag::reconcile(rows,links,
                                static_cast<std::size_t>(profile_max_columns));
                            std::cerr<<"HALIGN4_V33L_BATCH"
                                     <<"\ttarget_event="<<grp.first
                                     <<"\tparticipants="<<group_supported
                                     <<"\tlinks="<<links.size()
                                     <<"\taccepted="<<(merged.accepted?1:0)
                                     <<"\treason="<<merged.reason<<"\n";
                            if(!merged.accepted){
                                v33l_log<<grp.first<<'\t'<<group_supported<<'\t'<<links.size()
                                         <<"\t0\t"<<merged.reason<<'\t'<<width_<<'\t'<<width_
                                         <<"\t0\t0\n";
                                continue;
                            }
                            auto nextMap=makeMap(merged.rows);
                            const Pos before=width_;
                            rows=std::move(merged.rows);
                            columnOf=std::move(nextMap);
                            width_=static_cast<Pos>(rows[0].size());
                            ++v33l_committed;
                            v33l_added_pairs+=merged.added_residue_pairs;
                            v33l_merges+=merged.merged_columns;
                            v33l_log<<grp.first<<'\t'<<group_supported<<'\t'<<links.size()
                                     <<"\t1\tACCEPTED\t"<<before<<'\t'<<width_
                                     <<'\t'<<merged.merged_columns<<'\t'
                                     <<merged.added_residue_pairs<<'\n';
                        }
                    }
                    std::cerr<<"HALIGN4_V33L_ANCHOR_BATCH"
                             <<"\tcandidates="<<candidates_considered
                             <<"\tsupported="<<candidates_supported
                             <<"\tbatches_checked="<<batches_attempted
                             <<"\tbatches_committed="<<v33l_committed
                             <<"\tadded_pairs="<<v33l_added_pairs
                             <<"\tmerged_columns="<<v33l_merges
                             <<"\toverlap_rejected="<<overlap_rejected
                             <<"\tunanchored="<<unanchored
                             <<"\tstatus=OPT_IN_EXACT_ANCHOR_DAG_NO_GAP_EXTRAPOLATION\n";
                }
                if(dag_committed || k_committed || v33l_committed){
                    // Publication stays transactional in Stage's private temp
                    // directory, with the same final DNA audit as v3.3f.
                    for(std::size_t r=0;r<n;++r){
                        const auto tmp=dir_/("read_"+std::to_string(r)+".v33i");
                        std::ofstream out(tmp,std::ios::binary|std::ios::trunc);
                        if(!out)throw std::runtime_error("v3.3i cannot stage profile row");
                        out.write(rows[r].data(),static_cast<std::streamsize>(rows[r].size()));
                        out.flush();out.close();
                        if(!out || fs::file_size(tmp)!=width_)
                            throw std::runtime_error("v3.3i invalid staged row width");
                    }
                    for(std::size_t r=0;r<n;++r)
                        fs::rename(dir_/("read_"+std::to_string(r)+".v33i"),
                                   dir_/("read_"+std::to_string(r)+".raw"));
                }
            }
            v33i.flush();v33i.close();
            if(!v33i)throw std::runtime_error("v3.3i cannot finalize edit log");
            if(v33l_anchor_batch){
                v33l_log.flush();v33l_log.close();
                if(!v33l_log)throw std::runtime_error("v3.3L cannot finalize anchor journal");
            }
            std::cerr<<"HALIGN4_V33I_PROFILE_DAG"
                     <<"\tattempted="<<tried
                     <<"\tnative_pass="<<passed_native
                     <<"\tcommitted="<<dag_committed
                     <<"\tdag_checks="<<dag_checks
                     <<"\tmerged_columns="<<links_committed
                     <<"\tnew_pairs="<<pairs_recovered
                     <<"\tcycles="<<cycles
                     <<"\toccupancy_conflicts="<<occupancy_conflicts;
            for(const auto& entry:reasons)
                std::cerr<<"\t"<<entry.first<<"="<<entry.second;
            std::cerr<<"\tfinal_columns="
                     <<(profile_additive_sweep?first_pass_columns:width_)
                     <<"\tstatus=POST_V33F_ADDITIVE_PROFILE_DAG\n";
            if(profile_additive_sweep){
                std::cerr<<"HALIGN4_V33K_ADDITIVE_SWEEP"
                         <<"\tproposals_attempted="<<k_tried
                         <<"\tnative_pass="<<k_native_pass
                         <<"\tnative_probes="<<k_probes_aligned
                         <<"\tnative_probe_pass="<<k_probes_native_pass
                         <<"\tchosen_noncentral="<<k_chosen_noncentral
                         <<"\tcommitted="<<k_committed
                         <<"\tdag_checks="<<k_dag_checks
                         <<"\tmerged_columns="<<k_merged
                         <<"\tnew_pairs="<<k_new_pairs
                         <<"\tcycles="<<k_cycles
                         <<"\toccupancy_conflicts="<<k_occupancy_conflicts;
                for(const auto& entry:k_reasons)
                    std::cerr<<"\t"<<entry.first<<"="<<entry.second;
                std::cerr<<"\tbase_columns="<<first_pass_columns
                         <<"\tfinal_columns="<<width_
                         <<"\tstatus=POST_V33I_ADDITIVE_NONCENTRAL\n";
            }
            if(profile_probe_sweep)
                std::cerr<<"HALIGN4_V33J_PROBE_SWEEP"
                         <<"\\tproposals_attempted="<<tried
                         <<"\\tnative_probes="<<probes_aligned
                         <<"\\tnative_probe_pass="<<probes_native_pass
                         <<"\\tchosen_noncentral="<<probes_rescued
                         <<"\\tcommitted="<<dag_committed
                         <<"\\tstatus=ADDITIVE_DAG_PROBE_SELECTION\n";
        }
        if(private_private_windows){
            std::cerr<<"HALIGN4_V33F_PRIVATE_PRIVATE"
                     <<"\tgroups_seen="<<pp_groups_seen
                     <<"\tgroups_committed="<<pp_groups_committed
                     <<"\twindows_attempted="<<pp_windows_attempted
                     <<"\twindows_committed="<<pp_windows_committed
                     <<"\trecovered_pairs="<<pp_recovered_pairs
                     <<"\tstatus=NATIVE_MSA_EDIT_OPT_IN\n";
        }
        if(partial_enabled){
            std::cerr<<"HALIGN4_V33E_ELIGIBILITY\tqualified="<<qualified
                     <<"\tstructural_candidates="<<todo.size();
            for(const auto& entry:skip)
                std::cerr<<"\t"<<entry.first<<"="<<entry.second;
            std::cerr<<"\tstatus=REPORT_ONLY_FOR_SKIPS\n";
        }
        report.flush();report.close();
        if(!report)throw std::runtime_error("v3.3c report finalization failed");
        std::cerr<<"HALIGN4_V33C_NATIVE_RECONCILE"
                 <<"\tqualified="<<qualified<<"\tfull_align_attempts="<<attempts
                 <<"\tcommitted="<<commits<<"\tprivate_to_accepted="<<commit_accepted
                 <<"\tprivate_to_private="<<commit_private
                 <<"\tpartial_committed="<<partial_commits
                 <<"\tfinal_columns="<<width_
                 <<"\tstatus=POST_REPLAY_NATIVE_MSA_REPAIRED\n";
    }

    void replayDeferredAssembly(){
        if(!deferred_mode_)return;
        deferred_payload_.flush();
        deferred_payload_.close();
        if(!deferred_payload_)throw std::runtime_error("deferred payload finalization failed");
        const auto payload_path=dir_/"deferred_alignment_rows.bin";
        if(fs::file_size(payload_path)!=deferred_payload_bytes_)
            throw std::runtime_error("deferred payload size mismatch");
        std::ifstream payload(payload_path,std::ios::binary);
        if(!payload)throw std::runtime_error("deferred payload cannot be opened for replay");
        std::vector<Pos> replay_cursor(cursor_.size(),0);
        Pos replay_width=0;
        static constexpr Pos CHUNK=1<<16;
        for(const auto& ev:deferred_events_){
            if(ev.columns==0 || ev.column_begin!=replay_width ||
               ev.columns>std::numeric_limits<Pos>::max()-replay_width ||
               ev.rows.empty() || (ev.is_private && ev.rows.size()!=1))
                throw std::runtime_error("invalid deferred event geometry");
            std::vector<const DeferredRow*> selected(cursor_.size(),nullptr);
            for(const auto& row:ev.rows){
                if(row.read>=cursor_.size() || selected[row.read] ||
                   row.from!=replay_cursor[row.read] || row.to<row.from ||
                   row.to>fasta_.reads()[row.read].bases ||
                   (ev.is_private && row.to-row.from!=ev.columns) ||
                   (!ev.is_private && (row.to-row.from>ev.columns ||
                    row.payload_offset>deferred_payload_bytes_ ||
                    ev.columns>deferred_payload_bytes_-row.payload_offset)))
                    throw std::runtime_error("invalid deferred row / cursor / payload interval");
                selected[row.read]=&row;
            }
            for(std::size_t r=0;r<cursor_.size();++r){
                const auto* row=selected[r];
                if(!row){gaps(r,ev.columns);continue;}
                if(ev.is_private){
                    Pos pos=row->from;
                    while(pos<row->to){
                        const Pos take=std::min(CHUNK,row->to-pos);
                        write(r,fasta_.slice(r,pos,take,CHUNK));
                        pos+=take;
                    }
                }else{
                    payload.clear();
                    payload.seekg(static_cast<std::streamoff>(row->payload_offset));
                    if(!payload)throw std::runtime_error("deferred payload offset invalid");
                    Pos remaining=ev.columns;
                    std::string buf;
                    buf.resize(static_cast<std::size_t>(CHUNK));
                    while(remaining){
                        const auto take=static_cast<std::size_t>(std::min<Pos>(remaining,CHUNK));
                        payload.read(buf.data(),static_cast<std::streamsize>(take));
                        if(payload.gcount()!=static_cast<std::streamsize>(take))
                            throw std::runtime_error("truncated deferred alignment payload");
                        write(r,std::string(buf.data(),take));
                        remaining-=take;
                    }
                }
                replay_cursor[r]=row->to;
            }
            replay_width+=ev.columns;
        }
        if(replay_width!=width_ || replay_cursor!=cursor_)
            throw std::runtime_error("deferred replay differs from logical assembly");
        for(auto& out:spools_){
            out->flush();
            if(!*out)throw std::runtime_error("deferred replay flush failed");
        }
        for(std::size_t r=0;r<spools_.size();++r){
            const auto path=dir_/("read_"+std::to_string(r)+".raw");
            if(fs::file_size(path)!=width_)
                throw std::runtime_error("deferred replay MSA row width mismatch");
        }
        std::cerr<<"HALIGN4_V31_DEFERRED_ASSEMBLY"
                 <<"\tevents="<<deferred_events_.size()
                 <<"\tcolumns="<<replay_width
                 <<"\tpayload_bytes="<<deferred_payload_bytes_
                 <<"\tstatus=REPLAY_VERIFIED_NO_RESCUE\n";
    }
    // Shadow-only representation of the MSA assembly decisions. It records
    // every emitted column range for ALL input rows, including gap-only rows.
    // It does NOT defer writes or infer homology. That is a future stage.
    void recordShadow(Pos window,Pos block,const char* action,const char* note,
                      Pos col_begin,Pos columns,
                      const std::vector<std::size_t>& selected,
                      const std::vector<Pos>& begins,
                      const std::vector<Pos>& ends){
        if(!shadow_enabled_)return;
        if(columns==0 || col_begin!=shadow_columns_ ||
           col_begin>std::numeric_limits<Pos>::max()-columns ||
           col_begin+columns!=width_ ||
           selected.size()!=begins.size() || begins.size()!=ends.size())
            throw std::runtime_error("v3 shadow event geometry mismatch");
        std::vector<bool> seen(cursor_.size(),false);
        std::vector<Pos> from=shadow_cursor_,to=shadow_cursor_;
        for(std::size_t i=0;i<selected.size();++i){
            const auto r=selected[i];
            if(r>=seen.size() || seen[r] || begins[i]!=shadow_cursor_[r] ||
               ends[i]<begins[i] || ends[i]>fasta_.reads()[r].bases)
                throw std::runtime_error("v3 shadow duplicate/invalid read range");
            seen[r]=true;
            from[r]=begins[i];to[r]=ends[i];
        }
        for(std::size_t r=0;r<cursor_.size();++r){
            if(to[r]!=cursor_[r])throw std::runtime_error("v3 shadow cursor divergence");
            const char* kind=seen[r] ? action : "GAP";
            shadow_<<shadow_events_<<'\t'<<window<<'\t'<<block<<'\t'<<action<<'\t'
                   <<fasta_.reads()[r].id<<'\t'<<r<<'\t'<<kind<<'\t'
                   <<from[r]<<'\t'<<to[r]<<'\t'<<col_begin<<'\t'
                   <<(col_begin+columns)<<'\t'<<note<<'\n';
        }
        if(!shadow_)throw std::runtime_error("v3 shadow ledger write failed");
        shadow_cursor_=std::move(to);
        shadow_columns_=col_begin+columns;
        ++shadow_events_;
    }
    // This is a general exact-sequence invariant, not a species-specific rescue.
    // It applies only when original DNA is byte-for-byte equal, checked through
    // bounded FASTA slices. Differing or merely similar sequences are untouched.
    // Experimental Stage 10. Builds a separate, DNA-only global candidate
    // from exact anchors and bounded affine DP; NEVER consults FMAlign2/MAFFT.
    // Disabled by default and confined to the ultralong Stage::publish path.
    void tryGlobalQualityRealignment() {
        const char* shadow=std::getenv("HALIGN4_V35_GATE_SHADOW");
        if(shadow && std::string(shadow)!="1")
            throw std::invalid_argument("HALIGN4_V35_GATE_SHADOW accepts only 1");
        const char* v35_mode=std::getenv("HALIGN4_V35_GATE_MODE");
        if(v35_mode && std::string(v35_mode)!="A" && std::string(v35_mode)!="B")
            throw std::invalid_argument("HALIGN4_V35_GATE_MODE accepts only A or B");
        // V36 RC0 is strictly experimental and opt-in, only above V35-A.
        const char* v36_rc0=std::getenv("HALIGN4_V36_RC0");
        if(v36_rc0 && std::string(v36_rc0)!="1")
            throw std::invalid_argument("HALIGN4_V36_RC0 accepts only 1");
        if(v36_rc0 && (!v35_mode || std::string(v35_mode)!="A"))
            throw std::invalid_argument("V36 RC0 requires HALIGN4_V35_GATE_MODE=A");
        if(v36_rc0){
            const char* refine=std::getenv("HALIGN4_ULTRALONG_CONSERVATIVE_REFINE");
            if(refine && std::string(refine)=="1")
                throw std::invalid_argument("V36 RC0 cannot combine with conservative refiner");
        }
        const char* flag=std::getenv("HALIGN4_V34_STAR_REALIGN");
        if(!flag){
            if(shadow || v35_mode)throw std::invalid_argument("V35 shadow/mode requires HALIGN4_V34_STAR_REALIGN=1");
            return;
        }
        if(std::string(flag)!="1")
            throw std::invalid_argument("HALIGN4_V34_STAR_REALIGN accepts only 1");
        const std::size_t n=cursor_.size();
        if(n<2 || n>8 || width_>20000000){
            std::cerr<<"HALIGN4_V34_STAR_REALIGN\tstatus=SKIP_ROW_OR_WIDTH_CAP\n";
            return;
        }
        std::vector<std::string> dna;
        dna.reserve(n);
        std::vector<std::string> ids;
        std::vector<std::uint64_t> lengths;
        std::uint64_t total=0;
        for(std::size_t r=0;r<n;++r){
            const Pos len=fasta_.reads()[r].bases;
            if(len>64000000 || total>64000000-len){
                std::cerr<<"HALIGN4_V34_STAR_REALIGN\tstatus=SKIP_INPUT_CAP\n";
                return;
            }
            total+=len;
            dna.push_back(fasta_.slice(r,0,len,1ULL<<26));
            ids.push_back(fasta_.reads()[r].id);
            lengths.push_back(len);
        }
        auto candidate=quality_global::reconstruct(dna);
        if(!candidate.valid){
            std::cerr<<"HALIGN4_V34_STAR_REALIGN\tstatus=SKIP_CANDIDATE"
                     <<"\treason="<<candidate.reason<<"\n";
            return;
        }
        std::vector<fs::path> currentPaths,candidatePaths;
        currentPaths.reserve(n);candidatePaths.reserve(n);
        for(std::size_t r=0;r<n;++r){
            currentPaths.push_back(dir_/("read_"+std::to_string(r)+".raw"));
            const auto temp=dir_/("read_"+std::to_string(r)+".v34candidate");
            candidatePaths.push_back(temp);
            std::ofstream out(temp,std::ios::binary|std::ios::trunc);
            if(!out)throw std::runtime_error("v34 cannot stage candidate");
            out.write(candidate.rows[r].data(),static_cast<std::streamsize>(candidate.rows[r].size()));
            out.flush();out.close();
            if(!out || fs::file_size(temp)!=candidate.columns)
                throw std::runtime_error("v34 candidate spool width mismatch");
        }
        const auto before=sp_quality::score_raw_rows(currentPaths,ids,lengths,width_);
        const auto after=sp_quality::score_raw_rows(candidatePaths,ids,lengths,candidate.columns);
        // Independent of external comparators. Retention protects existing
        // substantial paired-column evidence; sparse pairs are diagnostic only.
        std::vector<std::vector<std::uint32_t>> newColumn(n);
        for(std::size_t r=0;r<n;++r){
            newColumn[r].resize(static_cast<std::size_t>(lengths[r]));
            std::size_t pos=0;
            for(std::size_t c=0;c<candidate.columns;++c){
                if(candidate.rows[r][c]!='-'){
                    if(pos>=newColumn[r].size())throw std::runtime_error("v34 candidate DNA overrun");
                    newColumn[r][pos++]=static_cast<std::uint32_t>(c);
                }
            }
            if(pos!=newColumn[r].size())throw std::runtime_error("v34 candidate DNA underrun");
        }
        std::vector<std::ifstream> old(n);
        for(std::size_t r=0;r<n;++r){
            old[r].open(currentPaths[r],std::ios::binary);
            if(!old[r])throw std::runtime_error("v34 cannot inspect baseline spool");
        }
        std::vector<std::uint64_t> positions(n,0);
        std::vector<std::vector<std::uint64_t>> oldLinks(n,std::vector<std::uint64_t>(n,0));
        std::vector<std::vector<std::uint64_t>> preserved(n,std::vector<std::uint64_t>(n,0));
        std::vector<char> bases(n);
        for(Pos c=0;c<width_;++c){
            for(std::size_t r=0;r<n;++r){
                if(!old[r].get(bases[r]))throw std::runtime_error("v34 baseline spool truncated");
            }
            for(std::size_t r=0;r<n;++r){
                if(bases[r]=='-')continue;
                for(std::size_t q=r+1;q<n;++q){
                    if(bases[q]=='-')continue;
                    ++oldLinks[r][q];
                    if(newColumn[r][positions[r]]==newColumn[q][positions[q]])
                        ++preserved[r][q];
                }
            }
            for(std::size_t r=0;r<n;++r)
                positions[r]+=(bases[r]!='-');
        }
        bool retention=true;
        bool shadow_retention80=true;
        std::uint64_t shadow_material_pairs=0;
        std::uint64_t allOld=0,allShared=0;
        for(std::size_t r=0;r<n;++r){
            if(positions[r]!=lengths[r])throw std::runtime_error("v34 baseline DNA length mismatch");
            for(std::size_t q=r+1;q<n;++q){
                allOld+=oldLinks[r][q];allShared+=preserved[r][q];
                // Do not use very sparse/unsupported old relationships to veto
                // a well supported reconstruction of the other pairs.
                if(oldLinks[r][q]>=100000 && preserved[r][q]*100<oldLinks[r][q]*90)
                    retention=false;
                if(oldLinks[r][q]>=100000){
                    ++shadow_material_pairs;
                    if(preserved[r][q]*100<oldLinks[r][q]*80)shadow_retention80=false;
                }
                std::cerr<<"HALIGN4_V34_PAIR_RETENTION\ta="<<ids[r]
                         <<"\tb="<<ids[q]<<"\told="<<oldLinks[r][q]
                         <<"\tshared="<<preserved[r][q]<<"\n";
            }
        }
        const bool score_gain=(after.fm_sum<before.fm_sum && after.sum_score<before.sum_score);
        const bool v34_accept=score_gain && retention;
        bool v35a_accept=false,v35b_accept=false;
        // Compute V35 decisions in shadow OR explicit experimental modes.
        // Only V35_A/B can affect publishing, never the default V34 path.
        if(shadow || v35_mode){
            bool dna_exact=true;
            for(std::size_t r=0;r<n;++r){
                if(candidate.rows[r].size()!=candidate.columns){
                    dna_exact=false;
                    continue;
                }
                std::size_t pos=0;
                for(const char base:candidate.rows[r]){
                    if(base=='-')continue;
                    if(pos>=dna[r].size() || base!=dna[r][pos]){
                        dna_exact=false;
                        break;
                    }
                    ++pos;
                }
                if(pos!=dna[r].size())dna_exact=false;
            }
            v35a_accept=score_gain && dna_exact;
            v35b_accept=v35a_accept && shadow_retention80;
            std::cerr<<"HALIGN4_V35_GATE_SHADOW"
                     <<"\tstatus=EVALUATED"
                     <<"\tv34_accept="<<v34_accept
                     <<"\tv35a_accept="<<v35a_accept
                     <<"\tv35b_accept="<<v35b_accept
                     <<"\tscore_gain="<<score_gain
                     <<"\tdna_exact="<<dna_exact
                     <<"\tretention90_pass="<<retention
                     <<"\tretention80_pass="<<shadow_retention80
                     <<"\tmaterial_pairs="<<shadow_material_pairs
                     <<"\tbaseline_fm_sp_sum="<<before.fm_sum
                     <<"\tcandidate_fm_sp_sum="<<after.fm_sum
                     <<"\tbaseline_linear_sp_sum="<<before.sum_score
                     <<"\tcandidate_linear_sp_sum="<<after.sum_score
                     <<"\tbaseline_columns="<<width_
                     <<"\tcandidate_columns="<<candidate.columns
                     <<"\tactual_gate="<<(v35_mode ? (std::string(v35_mode)=="A" ? "V35_A" : "V35_B") : "V34_UNCHANGED")<<"\n";
        }
        // V34 is strictly the default. A/B require explicit environment opt-in.
        const bool accept= !v35_mode ? v34_accept
                         : (std::string(v35_mode)=="A" ? v35a_accept : v35b_accept);
        if(v35_mode){
            std::cerr<<"HALIGN4_V35_GATE_DECISION"
                     <<"\tmode="<<v35_mode
                     <<"\taccept="<<accept
                     <<"\tv34_accept="<<v34_accept
                     <<"\tv35a_accept="<<v35a_accept
                     <<"\tv35b_accept="<<v35b_accept
                     <<"\tscore_gain="<<score_gain
                     <<"\tretention90_pass="<<retention
                     <<"\tretention80_pass="<<shadow_retention80
                     <<"\n";
        }
        std::cerr<<"HALIGN4_V34_STAR_REALIGN"
                 <<"\tstatus="<<(accept?"ACCEPTED_EXPERIMENTAL":"REJECTED_BY_GATE")
                 <<"\tcandidate_columns="<<candidate.columns
                 <<"\tbaseline_columns="<<width_
                 <<"\tbaseline_fm_sp_sum="<<before.fm_sum
                 <<"\tcandidate_fm_sp_sum="<<after.fm_sum
                 <<"\tbaseline_linear_sp_sum="<<before.sum_score
                 <<"\tcandidate_linear_sp_sum="<<after.sum_score
                 <<"\told_links="<<allOld<<"\tshared_old_links="<<allShared
                 <<"\tretention_pass="<<retention
                 <<"\tscore_gain="<<score_gain
                 <<"\talgorithm=EXACT_UNIQUE_ANCHORS_AFFINE_STAR"
                 <<"\tno_optimality_claim=1\n";
        // V36 is permitted to modify only a V35-A accepted proposal.
        // The V34 decision and V35 metrics above remain unchanged, and report
        // the pre-repair gate, not the V36 post-repair alignment.
        if(accept && v36_rc0){
            std::vector<fs::path> v36Paths;
            v36Paths.reserve(n);
            for(std::size_t r=0;r<n;++r)
                v36Paths.push_back(dir_/("read_"+std::to_string(r)+".v36candidate"));
            std::optional<halign4_v36_rc0::Result> repaired;
            try{
                halign4_v36_rc0::Rows baseline(n);
                for(std::size_t r=0;r<n;++r){
                    std::ifstream original(currentPaths[r],std::ios::binary);
                    if(!original || fs::file_size(currentPaths[r])!=width_)
                        throw std::runtime_error("V36_CANNOT_READ_V34_SPOOL");
                    baseline[r].resize(static_cast<std::size_t>(width_));
                    original.read(baseline[r].data(),static_cast<std::streamsize>(width_));
                    if(original.gcount()!=static_cast<std::streamsize>(width_))
                        throw std::runtime_error("V36_TRUNCATED_V34_SPOOL");
                }
                repaired=halign4_v36_rc0::repair(dna,baseline,candidate.rows);
                if(!repaired->steps.empty()){
                    const auto newwidth=repaired->rows.front().size();
                    for(std::size_t r=0;r<n;++r){
                        std::ofstream tmp(v36Paths[r],std::ios::binary|std::ios::trunc);
                        if(!tmp)throw std::runtime_error("V36_CANNOT_STAGE_SPOOL");
                        tmp.write(repaired->rows[r].data(),
                                  static_cast<std::streamsize>(repaired->rows[r].size()));
                        tmp.flush();tmp.close();
                        if(!tmp || fs::file_size(v36Paths[r])!=newwidth)
                            throw std::runtime_error("V36_SPOOL_WRITE_MISMATCH");
                    }
                }
            }catch(const std::exception& error){
                for(const auto& path:v36Paths){
                    std::error_code ec;fs::remove(path,ec);
                }
                // This catches only computation/staging failures. Publication
                // renames below are fail-fast; partial publication is NEVER hidden.
                std::cerr<<"HALIGN4_V36_RC0\tstatus=FALLBACK_V35_A"
                         <<"\treason="<<error.what()<<"\n";
                repaired.reset();
            }
            if(repaired){
                if(!repaired->steps.empty()){
                    for(std::size_t r=0;r<n;++r)
                        fs::rename(v36Paths[r],candidatePaths[r]);
                    candidate.columns=repaired->rows.front().size();
                    for(const auto& s:repaired->steps){
                        std::cerr<<"HALIGN4_V36_RC0_STEP"
                                 <<"\tstep="<<s.index
                                 <<"\treference="<<ids[s.reference]
                                 <<"\tmoved="<<ids[s.move]
                                 <<"\tlost_anchors="<<s.lost_anchors
                                 <<"\traw_span="<<s.span
                                 <<"\texact_gain_total="<<s.exact_gain
                                 <<"\tpositive_pairs="<<s.positive_pairs
                                 <<"\tnegative_pairs="<<s.negative_pairs
                                 <<"\tmismatch_delta_total="<<s.mismatch_delta
                                 <<"\tintervals_scored="<<s.scored_intervals
                                 <<"\tcolumns="<<s.columns<<"\n";
                    }
                }
                std::cerr<<"HALIGN4_V36_RC0"
                         <<"\tstatus=REPAIRED"
                         <<"\tsteps="<<repaired->steps.size()
                         <<"\tcolumns="<<candidate.columns
                         <<"\tpolicy=S1_max_total_exact"
                         <<"\toracle_used=0\n";
            }
        }else if(v36_rc0){
            std::cerr<<"HALIGN4_V36_RC0\tstatus=SKIPPED_V35_A_REJECTED\n";
        }
        if(accept){
            for(std::size_t r=0;r<n;++r)
                fs::rename(candidatePaths[r],currentPaths[r]);
            width_=candidate.columns;
        }else{
            for(const auto& path:candidatePaths)fs::remove(path);
        }
    }

    void synchronizeExactDuplicateRows() {
        const char* raw=std::getenv("HALIGN4_EXACT_DUPLICATES_OPT_IN");
        if(!raw)return;
        if(std::string(raw)!="1")
            throw std::invalid_argument("HALIGN4_EXACT_DUPLICATES_OPT_IN accepts only 1");
        const auto n=fasta_.reads().size();
        std::vector<std::size_t> group(n);
        for(std::size_t r=0;r<n;++r)group[r]=r;
        static constexpr std::uint64_t CHUNK=1<<16;
        const auto sameOriginalDNA=[&](std::size_t a,std::size_t b) {
            if(fasta_.reads()[a].bases!=fasta_.reads()[b].bases)return false;
            const auto length=fasta_.reads()[a].bases;
            for(Pos offset=0;offset<length;){
                const auto count=std::min<Pos>(CHUNK,length-offset);
                if(fasta_.slice(a,offset,count,CHUNK)!=fasta_.slice(b,offset,count,CHUNK))
                    return false;
                offset+=count;
            }
            return true;
        };
        for(std::size_t r=0;r<n;++r){
            for(std::size_t earlier=0;earlier<r;++earlier){
                if(sameOriginalDNA(earlier,r)) {group[r]=group[earlier];break;}
            }
        }
        bool any=false;
        for(std::size_t r=0;r<n;++r)if(group[r]!=r)any=true;
        if(!any)return;

        // Choose the representative using ONLY evidence already in the native
        // MSA: matched non-N residues against nonduplicate sequences, followed
        // by paired-column support. External aligners never enter this choice.
        std::vector<std::uint64_t> matches(n,0),paired(n,0);
        std::vector<std::ifstream> inputs(n);
        for(std::size_t r=0;r<n;++r){
            inputs[r].open(dir_/("read_"+std::to_string(r)+".raw"),std::ios::binary);
            if(!inputs[r] || fs::file_size(dir_/("read_"+std::to_string(r)+".raw"))!=width_)
                throw std::runtime_error("duplicate synchronization input spool invalid");
        }
        std::vector<std::string> slices(n);
        for(Pos start=0;start<width_;start+=CHUNK){
            const auto count=static_cast<std::size_t>(std::min<Pos>(CHUNK,width_-start));
            for(std::size_t r=0;r<n;++r){
                slices[r].resize(count);
                inputs[r].read(&slices[r][0],static_cast<std::streamsize>(count));
                if(inputs[r].gcount()!=static_cast<std::streamsize>(count))
                    throw std::runtime_error("duplicate synchronization truncated spool");
            }
            for(std::size_t r=0;r<n;++r){
                bool duplicate_group=false;
                for(std::size_t q=0;q<n;++q)if(q!=r && group[q]==group[r]){
                    duplicate_group=true;break;
                }
                if(!duplicate_group)continue;
                for(std::size_t col=0;col<count;++col){
                    const char a=slices[r][col];
                    if(a=='-')continue;
                    for(std::size_t q=0;q<n;++q){
                        if(group[q]==group[r])continue;
                        const char b=slices[q][col];
                        if(b=='-')continue;
                        ++paired[r];
                        if(a==b && a!='N')++matches[r];
                    }
                }
            }
        }
        for(auto& input:inputs){
            if(input.bad())throw std::runtime_error("duplicate synchronization spool read failure");
            input.close();
        }
        for(std::size_t leader=0;leader<n;++leader){
            if(group[leader]!=leader)continue;
            std::size_t representative=leader;
            for(std::size_t r=leader+1;r<n;++r){
                if(group[r]==leader &&
                  (matches[r]>matches[representative] ||
                   (matches[r]==matches[representative] && paired[r]>paired[representative])))
                    representative=r;
            }
            for(std::size_t r=leader;r<n;++r){
                if(group[r]!=leader || r==representative)continue;
                const auto from=dir_/("read_"+std::to_string(representative)+".raw");
                const auto to=dir_/("read_"+std::to_string(r)+".raw");
                fs::copy_file(from,to,fs::copy_options::overwrite_existing);
                if(fs::file_size(to)!=width_)
                    throw std::runtime_error("duplicate synchronization output width mismatch");
                journal_<<"DUPLICATE_ROW_SYNC\t0\t0\t"<<fasta_.reads()[r].id
                        <<"\t0\t"<<fasta_.reads()[r].bases
                        <<"\tNA\tNA\t"<<width_
                        <<"\tEXACT_DNA_REPRESENTATIVE="<<fasta_.reads()[representative].id<<'\n';
                std::cerr<<"HALIGN4_EXACT_DUPLICATES"
                         <<"\tread="<<fasta_.reads()[r].id
                         <<"\trepresentative="<<fasta_.reads()[representative].id
                         <<"\tmatched_support="<<matches[representative]
                         <<"\tpaired_support="<<paired[representative]
                         <<"\tdecision=SYNCHRONIZED_EXACT_DNA_ONLY\n";
            }
        }
    }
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
    fs::path dir_,out_,report_,v32_dest_,v33_dest_,v33b_dest_,v33c_dest_;
    const SparseFasta& fasta_;
    std::vector<Pos> cursor_;
    std::vector<std::unique_ptr<std::ofstream>> spools_;
    std::ofstream journal_;
    std::ofstream shadow_;
    std::ofstream deferred_payload_;
    std::vector<DeferredEvent> deferred_events_;
    Pos deferred_payload_bytes_=0;
    bool deferred_mode_=false;
    double v33_min_identity_=0.85;
    fs::path shadow_dest_;
    std::vector<Pos> shadow_cursor_;
    bool shadow_enabled_=false;
    Pos shadow_columns_=0,shadow_events_=0;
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
    Stage stage(out,side,fasta,cfg.min_reference_identity);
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
