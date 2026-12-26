/* Second, independent exhaustive generator for m=15 and D=12.
   Usage: dual q p     (C++20, no NDEBUG)
   Stored letters run in lexicographic order 0, 1, 2 as in the paper,
   so these row and label normalizations differ from distinct.cpp.
   Every four-label ridge is registered as soon as its fourth label occurs.
*/
#ifdef NDEBUG
#error Checks must be enabled.
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <numeric>
using std::array;
using std::vector;
using mask=unsigned;
constexpr int M=15, R=12;
int holes,rows,four;
mask is41=0, plus=0, all=0;
int imbalance[1<<R];
struct Word{
    mask support,minor,major;
    int weight,code;
    mask down,equal;
};
vector<Word> choices;
array<vector<int>,M+1> nextWords;
array<int,M> record;
array<int,R> leftMajor,leftMinor;
array<mask,R> occupants,small;
uint64_t count=0, visits=0;
struct Change{mask face;int old;};
int ridge[1<<M];
array<Change, R*5+4> history;
int changes=0;
unsigned bit(int i){
    assert(i>=0 && i<M);
    return 1u<<i;
}
int row_sign(int i){return (plus&bit(i))?1:-1;}
void add_word(int n,mask support,mask minor,int serial,int prev,mask desc,mask same){
    if(n==rows){
        int w=std::popcount(support);
        if(w==1 || (!holes && w<3))return;
        mask ones=(support&is41)|minor;
        if(imbalance[ones]!=0 || (w==2 && ones!=support))return;
        choices.push_back({support,minor,support^minor,w,serial,desc,same});
        return;
    }
    for(int letter=0;letter<=(n<four?1:2);letter++){
        mask s=support | (letter?bit(n):0);
        mask m=minor | (n>=four && letter==1?bit(n):0);
        auto d=desc,e=same;
        if(n && prev==letter)e|=bit(n-1);
        if(n && prev>letter)d|=bit(n-1);
        add_word(n+1,s,m,serial*3+letter,letter,d,e);
    }
}
bool pair_ok(const Word& x,const Word& y){
    if(!holes && x.support==y.support && (x.weight==3||x.code==y.code))return false;
    mask mixed=(x.major&y.minor)|(x.minor&y.major);
    mask both=x.major&y.major;
    return imbalance[mixed]+imbalance[both&is41]==imbalance[both&~is41];
}
bool save_four(int i,mask H){
    assert(H<(1u<<M) && std::popcount(H)==4);
    int missing=(i>=four && std::popcount(H&small[i])==2)?row_sign(i):-row_sign(i);
    if(ridge[H] && ridge[H]!=-missing)return false;
    assert(changes<int(history.size()));
    history[changes++]={H,ridge[H]};
    ridge[H]=ridge[H]==0 ? missing:2;
    return true;
}
bool check_ridges(mask add,int depth){
    for(;add;add&=add-1){
        int row=std::countr_zero(add);
        auto A=occupants[row];
        int d=std::popcount(A);
        if(d==4 && !save_four(row,A))return false;
        if(d==5){
            // Opposite signed cofactor assignments must not allow the same
            // entire five-set to appear as two distinct omitted facets.
            for(int earlier=four;earlier<row;++earlier)
                if(occupants[earlier]==A)return false;
            auto before=A^bit(depth);
            for(mask s=before;s;s&=s-1){
                mask v=s&-s;
                if(!save_four(row,A^v))return false;
            }
        }
    }
    return true;
}
bool budget(int k){
    int low=0,repeated=0;
    for(int i=0;i<k;++i){
        const auto &w=choices[record[i]];
        if(w.weight<=2)++low;
        else if(w.weight==3){
            for(int j=0;j<i;++j)if(choices[record[j]].support==w.support){
                ++repeated;break;
            }
        }
    }
    return (holes!=1||low<=1)&&low+repeated<=4*holes&&
           2*low+repeated<=5*holes+(holes==4?2:0);
}
void visit(int depth,int remaining,mask rows_equal){
    ++visits;
    if(depth==M){
        assert(!remaining);
        for(int i=0;i<rows;i++)assert(!leftMajor[i]&&!leftMinor[i]);
        if(holes&&!budget(depth))return;
        printf("u %d p %d",rows,four);
        for(int j:record)printf(" %u,%u",choices[j].support,choices[j].minor);
        putchar('\n');++count;return;
    }
    const int places=M-depth;
    mask required=0,mayMajor=0,mayMinor=0;
    for(int i=0;i<rows;++i){
        assert(leftMajor[i]>=0 && leftMinor[i]>=0);
        int need=leftMajor[i]+leftMinor[i];
        if(need>places)return;
        if(need==places)required|=bit(i);
        if(leftMajor[i])mayMajor|=bit(i);
        if(leftMinor[i])mayMinor|=bit(i);
    }
    const auto& valid=nextWords[depth];
    for(size_t a=0;a<valid.size();++a){
        const Word &x=choices[valid[a]];
        if(places*x.weight>remaining)break;
        if((x.down&rows_equal) || (x.minor&~mayMinor) || (x.major&~mayMajor)
                              || (required&~x.support)) continue;
        record[depth]=valid[a];
        if(holes && x.weight<=3 && !budget(depth+1))continue;
        auto c=changes;
        for(mask j=x.support;j;j&=j-1){
            int i=std::countr_zero(j);
            occupants[i]|=bit(depth);
            if(x.minor&bit(i)){small[i]|=bit(depth);--leftMinor[i];}
            else --leftMajor[i];
        }
        if(check_ridges(x.support,depth)){
            int todo=remaining-x.weight;
            if(places==1)visit(depth+1,todo,0);
            else{
                auto& available=nextWords[depth+1];
                available.clear();
                mask needed=0,seenM=0,seenN=0;
                for(int i=0;i<rows;++i){
                    if(leftMajor[i]+leftMinor[i]==places-1)needed|=bit(i);
                    if(!leftMajor[i])seenM|=bit(i);
                    if(!leftMinor[i])seenN|=bit(i);
                }
                mask forbidM=seenM,forbidN=seenN;
                const size_t begin=a+(!holes);
                for(size_t j=begin;j<valid.size();++j){
                    const Word &v=choices[valid[j]];
                    if(v.weight+(places-2)*x.weight>todo)break;
                    if((needed&~v.support)||(forbidM&v.major)||(forbidN&v.minor))continue;
                    if(!pair_ok(x,v))continue;
                    available.push_back(valid[j]);
                    seenM|=v.major;seenN|=v.minor;
                }
                if(seenM==all && seenN==all && !available.empty())
                    visit(depth+1,todo,rows_equal&x.equal);
            }
        }
        while(changes>c){
            auto old=history[--changes];ridge[old.face]=old.old;
        }
        for(mask j=x.support;j;j&=j-1){
            int i=std::countr_zero(j);
            occupants[i]^=bit(depth);
            if(x.minor&bit(i)){small[i]^=bit(depth);++leftMinor[i];}
            else ++leftMajor[i];
        }
    }
}
int main(int argc,char**argv){
    if(argc!=3)return 2;
    auto start=std::chrono::steady_clock::now();
    holes=atoi(argv[1]);four=atoi(argv[2]);rows=12-2*holes;
    assert(0<=holes && holes<=4 && four>=0 && four<=rows && four%2==0);
    all=(1u<<rows)-1;is41=(1u<<four)-1;
    for(int i=0;i<rows;++i){
        bool type=i<four;
        if((type && 2*i<four)||(!type && 2*i<rows+four))plus|=bit(i);
        leftMajor[i]=type?4:3;leftMinor[i]=type?0:2;
    }
    mask tie=0;
    for(int i=0;i+1<rows;++i)if((i<four)==(i+1<four) && row_sign(i)==row_sign(i+1))tie|=bit(i);
    for(mask k=0;k<=all;++k)
        imbalance[k]=2*std::popcount(k&plus)-std::popcount(k);
    add_word(0,0,0,0,-1,0,0);
    std::sort(choices.begin(),choices.end(),[](const Word& a,const Word& b){
        return a.weight==b.weight?a.code<b.code:a.weight<b.weight;
    });
    nextWords[0].resize(choices.size());std::iota(nextWords[0].begin(),nextWords[0].end(),0);
    visit(0,5*rows-four,tie);
    assert(changes==0);
    for(int h:ridge)assert(!h);
    assert(!ferror(stdout) && fflush(stdout)==0);
    auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start);
    fprintf(stderr,"finished q %d p %d records %llu visits %llu words %zu seconds %.3f\n",
        holes,four,(unsigned long long)count,(unsigned long long)visits,choices.size(),seconds.count());
}
