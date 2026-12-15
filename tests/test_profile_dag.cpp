#include "ultralong/profile_dag_merge.hpp"
#include <cassert>
#include <iostream>
#include <vector>
int main(){
    using ultralong::profile_dag::reconcile;
    // A/B form a 4-column profile; C remains in a later PRIVATE block.
    const std::vector<std::string> old={"ACGT----","ACGT----","----ACGT"};
    const std::vector<std::pair<std::uint32_t,std::uint32_t>> links={{4,0},{5,1},{6,2},{7,3}};
    const auto ok=reconcile(old,links);
    assert(ok.accepted&&ok.rows.size()==3&&ok.rows[0]=="ACGT"&&ok.rows[2]=="ACGT");
    assert(ok.added_residue_pairs==8&&ok.merged_columns==4);
    const auto incompatible=reconcile(old,{{4,0},{5,3},{6,2},{7,1}});
    assert(!incompatible.accepted&&incompatible.reason=="PRECEDENCE_CYCLE");
    const auto duplicate=reconcile(old,{{0,1}});
    assert(!duplicate.accepted&&duplicate.reason=="ROW_OCCUPANCY_CONFLICT");
    const auto none=reconcile(old,{});
    assert(!none.accepted&&none.reason=="NO_LINKS");
    // Multirow profile remains an intact unit during a third-read addition.
    const auto extended=reconcile({"ACGT----", "A-GT----", "----ACGT"},links);
    assert(extended.accepted&&extended.added_residue_pairs==7);
    std::cout<<"V33I_PROFILE_DAG_SYNTHETIC=PASS\n";
}
