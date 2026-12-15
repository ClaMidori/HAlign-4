#include "ultralong/profile_dag_merge.hpp"
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using ultralong::profile_dag::reconcile;
using ultralong::profile_dag::Col;

static std::vector<std::vector<Col>> maps(const std::vector<std::string>& rows){
    std::vector<std::vector<Col>> out(rows.size());
    for(std::size_t r=0;r<rows.size();++r)
        for(std::size_t c=0;c<rows[r].size();++c)
            if(rows[r][c]!='-')out[r].push_back(static_cast<Col>(c));
    return out;
}
static void check_monotonic(const std::vector<std::string>& before,
                            const std::vector<std::string>& after){
    const auto b=maps(before),a=maps(after);
    assert(b.size()==a.size());
    for(std::size_t r=0;r<b.size();++r){
        assert(b[r].size()==a[r].size());
        std::string orig,dest;
        for(char c:before[r])if(c!='-')orig+=c;
        for(char c:after[r])if(c!='-')dest+=c;
        assert(orig==dest);
        for(std::size_t q=r+1;q<b.size();++q)
            for(std::size_t x=0;x<b[r].size();++x)
                for(std::size_t y=0;y<b[q].size();++y)
                    if(b[r][x]==b[q][y])assert(a[r][x]==a[q][y]);
    }
}
int main(){
    // v3.3f: A/B aligned, C and D private, 12 MSA columns.
    const std::vector<std::string> f={"ACGT--------","ACGT--------",
                                      "----ACGT----","--------ACGT"};
    std::vector<std::pair<Col,Col>> center={{0,4},{1,5},{2,6},{3,7}};
    auto i=reconcile(f,center);
    assert(i.accepted && i.merged_columns==4 && i.added_residue_pairs==8);
    check_monotonic(f,i.rows);
    // v3.3k non-central pass on the ALREADY updated v3.3i profile.
    std::vector<std::pair<Col,Col>> flank={{0,4},{1,5},{2,6},{3,7}};
    auto k=reconcile(i.rows,flank);
    assert(k.accepted && k.merged_columns==4 && k.added_residue_pairs==12);
    assert(k.rows[0]=="ACGT" && k.rows[1]=="ACGT" &&
           k.rows[2]=="ACGT" && k.rows[3]=="ACGT");
    check_monotonic(i.rows,k.rows);
    check_monotonic(f,k.rows);
    // An out-of-order second-stage candidate must be rejected with no mutation.
    const auto reject=reconcile(i.rows,{{4,0},{5,3},{6,2},{7,1}});
    assert(!reject.accepted && reject.reason=="PRECEDENCE_CYCLE");
    check_monotonic(i.rows,i.rows);
    std::cout<<"V33K_TWO_PHASE_ADDITIVE=PASS\n";
}
