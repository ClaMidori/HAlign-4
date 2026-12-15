#include "ultralong/profile_dag_merge.hpp"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using ultralong::profile_dag::reconcile;
static std::vector<std::vector<unsigned>> coords(const std::vector<std::string>& rows){
    const auto n=rows.size();
    std::vector<std::vector<unsigned>> map(n);
    for(std::size_t r=0;r<n;++r)
        for(std::size_t c=0;c<rows[r].size();++c)
            if(rows[r][c]!='-') map[r].push_back(static_cast<unsigned>(c));
    return map;
}
static void assert_old_pairs_retained(const std::vector<std::string>& before,
                                      const std::vector<std::string>& after){
    const auto b=coords(before), a=coords(after);
    for(std::size_t i=0;i<b.size();++i){
        assert(b[i].size()==a[i].size());
        for(std::size_t j=i+1;j<b.size();++j)
            for(std::size_t x=0;x<b[i].size();++x)
                for(std::size_t y=0;y<b[j].size();++y)
                    if(b[i][x]==b[j][y]) assert(a[i][x]==a[j][y]);
    }
}
int main(){
    std::mt19937 rng(1234);
    for(int round=0;round<200;++round){
        const int n=3+static_cast<int>(rng()%3), w=12+static_cast<int>(rng()%20);
        std::vector<std::string> rows(n,std::string(w,'-'));
        for(int c=0;c<w;++c){
            bool present=false;
            for(int r=0;r<n;++r)
                if(rng()%4==0){rows[r][c]="ACGT"[rng()%4];present=true;}
            if(!present)rows[rng()%n][c]='A';
        }
        for(int trial=0;trial<5;++trial){
            const std::uint32_t x=rng()%w,y=rng()%w;
            const auto result=reconcile(rows,{{x,y}},100);
            if(result.accepted){
                assert_old_pairs_retained(rows,result.rows);
                assert(result.rows.front().size()+result.merged_columns==rows.front().size());
                rows=result.rows;
                // w changes after commits
                break;
            }
        }
    }
    std::cout << "V33I_RANDOM_PRESERVATION=PASS\n";
}
