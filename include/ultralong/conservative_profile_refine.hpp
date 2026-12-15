#pragma once
// HAlign-4: conservative 3+1 ultralong local profile refinement, C++20 native.
// NO oracle, no external aligners, no Python at run time.
// Operates only in a PRIVATE stage directory, before FASTA publication.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace halign4_conservative {
namespace fs=std::filesystem;
constexpr std::size_t K=31, STATES=27;
constexpr std::int64_t NEG=std::numeric_limits<std::int64_t>::min()/8;
struct Config {std::size_t max_windows=12,max_cells=4000000,max_width=12000000,stride=64,min_length=25,max_window_columns=1000;};
struct Summary {std::size_t examined=0, accepted=0, added_pairs=0, lost_pairs=0, old_columns=0, columns=0; std::int64_t score_delta=0;bool skipped=false;};
inline int dna(char c){switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}}
inline void rectangular(const std::array<std::string,4>& r){const auto n=r[0].size();if(!n||std::any_of(r.begin(),r.end(),[n](const auto& x){return x.size()!=n;}))throw std::runtime_error("REFINER_NON_RECTANGULAR");}
inline std::int64_t score(const std::array<std::string,4>& r){
 rectangular(r);std::array<int,3> state{};std::int64_t total=0;
 for(std::size_t c=0;c<r[0].size();++c)for(int i=0;i<3;++i){
  const auto a=r[static_cast<std::size_t>(i)][c],b=r[3][c];
  if(a=='-'&&b=='-')continue;
  if(a!='-'&&b!='-'){if(a!='N'&&b!='N')total+=(a==b?3:-4);state[static_cast<std::size_t>(i)]=0;}
  else{const int now=b=='-'?1:2;total+=-1+(state[static_cast<std::size_t>(i)]==now?0:-6);state[static_cast<std::size_t>(i)]=now;}
 }
 return total;
}
inline std::string ungap(const std::string& s){std::string res;res.reserve(s.size());for(char ch:s)if(ch!='-')res.push_back(ch);return res;}
struct Anchor{std::size_t col=0,p3=0,p4=0;std::uint64_t key=0;};
inline std::uint64_t code(const std::string& bases,std::size_t first){
 std::uint64_t key=0;for(std::size_t i=0;i<K;++i){const int d=dna(bases[first+i]);if(d<0)throw std::logic_error("NON_ACGT_SEED");key=(key<<2)|static_cast<std::uint64_t>(d);}return key;
}
inline std::vector<Anchor> sampled_anchors(const std::string& a,const std::string& b,std::size_t stride){
 if(a.size()!=b.size()||!stride)throw std::runtime_error("BAD_ANCHOR_ROWS");
 std::vector<Anchor> anchors;
 std::size_t r3=0,r4=0;std::vector<std::pair<std::size_t,std::pair<std::size_t,std::size_t>>> run;
 const auto flush=[&](){
  if(run.size()<K)return;
  const auto append=[&](std::size_t offset){auto v=run[offset];anchors.push_back({v.first,v.second.first,v.second.second,code(a,v.first)});};
  for(std::size_t j=0;j+K<=run.size();j+=stride)append(j);
  const std::size_t last=run.size()-K;
  if((last%stride)!=0)append(last);
 };
 for(std::size_t c=0;c<a.size();++c){
  if(a[c]==b[c]&&dna(a[c])>=0){run.push_back({c,{r3,r4}});}else{flush();run.clear();}
  r3+=a[c]!='-';r4+=b[c]!='-';
 }
 flush();return anchors;
}
inline std::unordered_map<std::uint64_t,unsigned char> count_keys(const std::string& raw,const std::unordered_set<std::uint64_t>& keys){
 std::unordered_map<std::uint64_t,unsigned char> counts;counts.reserve(keys.size());
 constexpr std::uint64_t MASK=(std::uint64_t{1}<<62)-1;
 std::uint64_t val=0;unsigned valid=0;
 for(char x:raw){const int d=dna(x);if(d<0){val=0;valid=0;continue;}val=((val<<2)|static_cast<std::uint64_t>(d))&MASK;valid=std::min<unsigned>(31,valid+1);if(valid==31&&keys.count(val)){auto& c=counts[val];if(c<2)++c;}}
 return counts;
}
struct Window {Anchor left,right;std::size_t col_start=0,col_end=0,profcols=0,nbases=0,gaps=0,mismatches=0,bin=0;int kind=0;};
inline std::vector<Window> choose(const std::array<std::string,4>& msa,const Config& cfg){
 rectangular(msa);auto candidates=sampled_anchors(msa[2],msa[3],cfg.stride);
 std::unordered_set<std::uint64_t> keys;keys.reserve(candidates.size());for(const auto& x:candidates)keys.insert(x.key);
 const auto counts3=count_keys(ungap(msa[2]),keys),counts4=count_keys(ungap(msa[3]),keys);
 std::vector<Anchor> unique;
 for(const auto& x:candidates){const auto i=counts3.find(x.key),j=counts4.find(x.key);if(i!=counts3.end()&&j!=counts4.end()&&i->second==1&&j->second==1)unique.push_back(x);}
 std::sort(unique.begin(),unique.end(),[](const Anchor& a,const Anchor& b){return a.col<b.col;});
 unique.erase(std::unique(unique.begin(),unique.end(),[](const Anchor& a,const Anchor& b){return a.col==b.col;}),unique.end());
 std::vector<Window> eligible;
 for(std::size_t i=1;i<unique.size();++i){
  const auto& l=unique[i-1];const auto& r=unique[i];
  if(r.p3<=l.p3+K || r.p4<=l.p4+K || r.col<=l.col+K)continue;
  const auto m3=r.p3-l.p3-K,m4=r.p4-l.p4-K;
  if(m3<cfg.min_length||m4<cfg.min_length)continue;
  const std::size_t s=l.col+K,e=r.col,span=e-s;
  if(span>cfg.max_window_columns)continue;
  std::size_t pcols=0,gaps=0,mismatch=0,bases4=0;
  for(std::size_t c=s;c<e;++c){
   const bool a=msa[0][c]!='-'||msa[1][c]!='-'||msa[2][c]!='-';
   pcols+=a;bases4+=msa[3][c]!='-';gaps+=(msa[2][c]=='-')+(msa[3][c]=='-');
   mismatch+=msa[2][c]!='-'&&msa[3][c]!='-'&&msa[2][c]!=msa[3][c];
  }
  if(!pcols||m4!=bases4)continue;
  // Prevent allocation size overflow; C++ DP uses 27 states per cell.
  if(pcols+1>cfg.max_cells/STATES/(m4+1))continue;
  const auto kind=(gaps>=6||std::max(m3,m4)-std::min(m3,m4)>=6)?0:(mismatch>=4?1:2);
  eligible.push_back(Window{l,r,s,e,pcols,m4,gaps,mismatch,l.p3/50000,kind});
 }
 std::vector<Window> selected;std::unordered_set<std::size_t> usedbins;
 const auto prio=[](const Window& a,const Window& b){
  if(a.gaps!=b.gaps)return a.gaps>b.gaps;
  if(a.mismatches!=b.mismatches)return a.mismatches>b.mismatches;
  if(a.profcols!=b.profcols)return a.profcols>b.profcols;
  return a.left.p3<b.left.p3;
 };
 const std::size_t gapquota=std::max<std::size_t>(1,static_cast<std::size_t>(std::lround(cfg.max_windows*0.60)));
 const std::size_t mismatchquota=std::max<std::size_t>(1,static_cast<std::size_t>(std::lround(cfg.max_windows*0.25)));
 const std::array<std::size_t,3> quota={gapquota,mismatchquota,
  std::max<std::size_t>(1,cfg.max_windows>gapquota+mismatchquota?cfg.max_windows-gapquota-mismatchquota:1)};
 for(int kind=0;kind<3;++kind){
  auto filtered=eligible;filtered.erase(std::remove_if(filtered.begin(),filtered.end(),[kind](const Window& w){return w.kind!=kind;}),filtered.end());
  std::sort(filtered.begin(),filtered.end(),prio);
  std::size_t cnt=0;
  for(const auto& w:filtered){if(selected.size()>=cfg.max_windows||cnt>=quota[static_cast<std::size_t>(kind)])break;
   if(usedbins.insert(w.bin).second){selected.push_back(w);++cnt;}
  }
 }
 std::sort(eligible.begin(),eligible.end(),prio);
 for(const auto& w:eligible){if(selected.size()>=cfg.max_windows)break;if(usedbins.insert(w.bin).second)selected.push_back(w);}
 std::sort(selected.begin(),selected.end(),[](const Window& a,const Window& b){return a.col_start<b.col_start;});
 return selected;
}
struct Cell{std::int64_t s=NEG;std::uint8_t prev=255,op=255;};
inline std::array<std::string,4> sp_dp(const std::array<std::string,3>& A,const std::string& B,const Config& cfg){
 const auto m=A[0].size(),n=B.size();
 if(!m||!n||A[1].size()!=m||A[2].size()!=m||m+1>cfg.max_cells/STATES/(n+1))throw std::runtime_error("SP_DP_BUDGET");
 const std::size_t nn=n+1;std::vector<Cell> dp((m+1)*nn*STATES);
 const auto idx=[nn](std::size_t i,std::size_t j,int s){return (i*nn+j)*STATES+static_cast<std::size_t>(s);};
 dp[0].s=0;
 for(std::size_t i=0;i<=m;++i)for(std::size_t j=0;j<=n;++j){
  if(i==0&&j==0)continue;
  const auto relax=[&](std::size_t pi,std::size_t pj,std::uint8_t op){
   const char aa[3]={op==2?'-':A[0][i-1],op==2?'-':A[1][i-1],op==2?'-':A[2][i-1]};
   const char bb=op==1?'-':B[j-1];
   for(int state=0;state<static_cast<int>(STATES);++state){
    const auto& prev=dp[idx(pi,pj,state)];if(prev.s<=NEG/2)continue;
    int next=0,mul=1;std::int64_t gain=0;
    for(int r=0;r<3;++r){
     const auto x=aa[r];int prior=(state/mul)%3,now=prior;
     if(x!='-'&&bb!='-'){now=0;if(x!='N'&&bb!='N')gain+=x==bb?3:-4;}
     else if(x!='-'&&bb=='-'){now=1;gain+=-1+(prior==1?0:-6);}
     else if(x=='-'&&bb!='-'){now=2;gain+=-1+(prior==2?0:-6);}
     next+=now*mul;mul*=3;
    }
    auto& dest=dp[idx(i,j,next)];const auto val=prev.s+gain;
    if(val>dest.s){dest.s=val;dest.prev=static_cast<std::uint8_t>(state);dest.op=op;}
   }
  };
  if(i&&j)relax(i-1,j-1,0);
  if(i)relax(i-1,j,1);
  if(j)relax(i,j-1,2);
 }
 int state=0;for(int i=1;i<static_cast<int>(STATES);++i)if(dp[idx(m,n,i)].s>dp[idx(m,n,state)].s)state=i;
 if(dp[idx(m,n,state)].s<=NEG/2)throw std::runtime_error("SP_DP_NO_PATH");
 std::array<std::string,4> out;std::size_t i=m,j=n;
 while(i||j){const auto& c=dp[idx(i,j,state)];if(c.prev==255)throw std::runtime_error("SP_DP_TRACEBACK");
  if(c.op==0){for(int r=0;r<3;++r)out[static_cast<std::size_t>(r)].push_back(A[static_cast<std::size_t>(r)][i-1]);out[3].push_back(B[j-1]);--i;--j;}
  else if(c.op==1){for(int r=0;r<3;++r)out[static_cast<std::size_t>(r)].push_back(A[static_cast<std::size_t>(r)][i-1]);out[3].push_back('-');--i;}
  else if(c.op==2){for(int r=0;r<3;++r)out[static_cast<std::size_t>(r)].push_back('-');out[3].push_back(B[j-1]);--j;}
  else throw std::runtime_error("SP_DP_TRACEBACK_OP");
  state=c.prev;
 }
 for(auto& row:out)std::reverse(row.begin(),row.end());
 return out;
}
inline std::array<std::string,4> slice(const std::array<std::string,4>& rows,std::size_t s,std::size_t e){std::array<std::string,4> out;for(int i=0;i<4;++i)out[static_cast<std::size_t>(i)]=rows[static_cast<std::size_t>(i)].substr(s,e-s);return out;}
inline std::size_t lost_or_new_pairs(const std::array<std::string,4>& before,
                                     const std::array<std::string,4>& after,bool& lost){
 // O(width) memory/time per pair: old partner as a 32-bit raw coordinate, not a
 // huge unordered_map of millions of (raw_i,raw_j) tuples.
 rectangular(before);rectangular(after);
 std::size_t added=0;lost=false;
 constexpr std::uint32_t NONE=std::numeric_limits<std::uint32_t>::max();
 for(int ia=0;ia<4;++ia)for(int ib=ia+1;ib<4;++ib){
  const auto a=static_cast<std::size_t>(ia),b=static_cast<std::size_t>(ib);
  const std::size_t n_a=static_cast<std::size_t>(std::count_if(before[a].begin(),before[a].end(),[](char c){return c!='-';}));
  if(n_a>=NONE)throw std::runtime_error("REFINER_TOO_MANY_BASES_FOR_PARTNER_MAP");
  std::vector<std::uint32_t> partner(n_a,NONE);
  std::size_t p=0,q=0,old_count=0,retained=0;
  for(std::size_t c=0;c<before[a].size();++c){
   const bool aa=before[a][c]!='-',bb=before[b][c]!='-';
   if(aa&&bb){if(q>=NONE)throw std::runtime_error("REFINER_COORD_OVERFLOW");partner[p]=static_cast<std::uint32_t>(q);++old_count;}
   p+=aa;q+=bb;
  }
  if(p!=n_a)throw std::runtime_error("REFINER_INTERNAL_COUNT_ERROR");
  p=q=0;
  for(std::size_t c=0;c<after[a].size();++c){
   const bool aa=after[a][c]!='-',bb=after[b][c]!='-';
   if(aa&&bb){
    if(p>=partner.size())throw std::runtime_error("REFINER_PAIR_DNA_LENGTH_CHANGED");
    if(partner[p]!=NONE){
     if(partner[p]!=q){lost=true;return 0;}
     ++retained;
    }else ++added;
   }
   p+=aa;q+=bb;
  }
  if(p!=n_a || retained!=old_count){lost=true;return 0;}
 }
 return added;
}
inline Summary refine(const std::array<std::string,4>& original,std::array<std::string,4>& result,Config cfg={}){
 rectangular(original);Summary report;report.old_columns=original[0].size();report.columns=report.old_columns;result=original;
 if(report.old_columns>cfg.max_width){report.skipped=true;return report;}
 const auto windows=choose(original,cfg);
 struct Accepted{std::size_t start,end,added;std::array<std::string,4> rows;};
 std::vector<Accepted> winners;
 for(const auto& w:windows){
  ++report.examined;const auto before=slice(original,w.col_start,w.col_end);
  std::array<std::string,3> A;
  for(std::size_t col=0;col<before[0].size();++col){
   if(before[0][col]=='-'&&before[1][col]=='-'&&before[2][col]=='-')continue;
   for(int r=0;r<3;++r)A[static_cast<std::size_t>(r)].push_back(before[static_cast<std::size_t>(r)][col]);
  }
  const std::string B=ungap(before[3]);
  if(B.size()!=w.nbases || A[0].size()!=w.profcols)throw std::runtime_error("REFINER_PROFILE_WINDOW_DRIFT");
  const auto after=sp_dp(A,B,cfg);
  if(after[0].empty())continue;
  bool intact=true;for(int r=0;r<4;++r)intact&=ungap(before[static_cast<std::size_t>(r)])==ungap(after[static_cast<std::size_t>(r)]);
  if(!intact)throw std::runtime_error("REFINER_LOCAL_DNA_BROKEN");
  bool lost=false;const auto added=lost_or_new_pairs(before,after,lost);
  if(lost||!added||score(after)<=score(before))continue;
  // Adjacent anchors can be shared; interiors may not overlap.
  if(!winners.empty()&&w.col_start<winners.back().end)throw std::runtime_error("REFINER_OVERLAPPING_ACCEPTED_WINDOWS");
  winners.push_back({w.col_start,w.col_end,added,after});
 }
 if(winners.empty())return report;
 std::array<std::string,4> candidate;
 for(int r=0;r<4;++r){std::size_t col=0;for(const auto& w:winners){candidate[static_cast<std::size_t>(r)]+=original[static_cast<std::size_t>(r)].substr(col,w.start-col);candidate[static_cast<std::size_t>(r)]+=w.rows[static_cast<std::size_t>(r)];col=w.end;}
  candidate[static_cast<std::size_t>(r)]+=original[static_cast<std::size_t>(r)].substr(col);}
 rectangular(candidate);
 for(int r=0;r<4;++r)if(ungap(original[static_cast<std::size_t>(r)])!=ungap(candidate[static_cast<std::size_t>(r)]))throw std::runtime_error("REFINER_GLOBAL_DNA_BROKEN");
 const auto gain=score(candidate)-score(original);if(gain<=0)throw std::runtime_error("REFINER_GLOBAL_SCORE_REGRESSION");
 // Independently audit six genome-wide pair maps. This is deliberately strict.
 bool lost=false;const auto full_added=lost_or_new_pairs(original,candidate,lost);
 std::size_t local_added=0;for(const auto& w:winners)local_added+=w.added;
 if(lost||full_added!=local_added)throw std::runtime_error("REFINER_GLOBAL_PAIRS_REGRESSION");
 result=std::move(candidate);report.accepted=winners.size();report.columns=result[0].size();report.added_pairs=full_added;report.score_delta=gain;
 return report;
}
inline Summary refine_staged_rows(const fs::path& dir,std::size_t reads,std::size_t old_columns,Config cfg={}){
 Summary no;no.old_columns=old_columns;no.columns=old_columns;
 if(reads!=4 || old_columns>cfg.max_width){no.skipped=true;return no;}
 std::array<std::string,4> original;
 for(std::size_t r=0;r<4;++r){const auto path=dir/("read_"+std::to_string(r)+".raw");
  std::ifstream file(path,std::ios::binary);if(!file)throw std::runtime_error("REFINER_CANNOT_READ_SPOOL");
  original[r].assign(std::istreambuf_iterator<char>(file),std::istreambuf_iterator<char>());
  if(original[r].size()!=old_columns||file.bad())throw std::runtime_error("REFINER_BAD_SPOOL_WIDTH");
 }
 std::array<std::string,4> next;auto result=refine(original,next,cfg);
 if(!result.accepted)return result;
 for(std::size_t r=0;r<4;++r){const auto path=dir/("read_"+std::to_string(r)+".refined");
  std::ofstream f(path,std::ios::binary|std::ios::trunc);if(!f)throw std::runtime_error("REFINER_CANNOT_WRITE_TEMP");
  f.write(next[r].data(),static_cast<std::streamsize>(next[r].size()));f.flush();f.close();if(!f)throw std::runtime_error("REFINER_SPOOL_WRITE_FAILED");
 }
 // Stage directory is PRIVATE and unpublished; failure of any rename aborts the
 // whole publish, whose destructor removes all rows. Never touches user files.
 for(std::size_t r=0;r<4;++r)fs::rename(dir/("read_"+std::to_string(r)+".refined"),dir/("read_"+std::to_string(r)+".raw"));
 return result;
}
}
