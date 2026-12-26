/* Exact packed queue for radius.cpp.  W is the full 6-element flip set;
   a move toggles its six 5-faces. Store a path by the ordered list of W's.
   Merging is by equality of the resulting facet sets, evaluated exactly.
   Requires C++20 with 128-bit unsigned integers. */
#define main full_tables_demo
#include "radius.cpp"
#undef main
#include <deque>
static U key5[8192],key6[8192],seed8=653496;
static U initial[128];
static deque<Mask> words;
static vector<uint32_t> slots;
static U rnd8(){
    seed8^=seed8<<13;seed8^=seed8>>7;seed8^=seed8<<17;return seed8;
}
static U digest8(Mask path){
    U r=0;
    for(;path;path>>=13)r^=key6[I(path&full)];
    return r;
}
static void toggle(U v[],Mask path){
    for(;path;path>>=13){
        I w=I(path&full);
        ALL(k,w){I m=w^LO(k);v[m>>6]^=U(1)<<(m&63);}
    }
}
static bool equivalent(Mask a,Mask b){
    if(a==b)return true;
    U temp[128]={};
    toggle(temp,a);toggle(temp,b);
    for(auto x:temp)if(x)return false;
    return true;
}
static void record8(Mask path,U hash){
    size_t i=(hash^(hash>>32))&(slots.size()-1);
    while(slots[i]){
        Mask other=words[slots[i]-1];
        if(other==path||(digest8(other)==hash&&equivalent(other,path)))return;
        i=(i+1)&(slots.size()-1);
    }
    assert(words.size()*10<slots.size()*8);
    words.push_back(path);
    slots[i]=(uint32_t)words.size();
}
static Table unpack8(Mask path){
    U temp[128];memcpy(temp,initial,sizeof initial);
    toggle(temp,path);Table a;a.reserve(bound);
    for(int k=0;k<128;k++)ALL(s,temp[k])a.push_back(64*k+__builtin_ctzll(s));
    assert(a.size()<=bound);return a;
}
static void generate8(Mask path){
    U hash=digest8(path);
    for(int j=0;j<n;j++){
        I f=F[j];
        ALL(y,(full^f)){
            I w=f|LO(y);
            Mask g=star[w];
            assert(g&BIT(j));
            if(ix(g)!=j)continue;
            int k=pop(g);
            if(k<2||k>4)continue;
            I left=0;
            ALL(x,g)left|=w^F[ix(x)];
            assert(__builtin_popcount(left)==k);
            if(face[left])continue;
            tot[9]++;
            record8((path<<13)|w,hash^key6[w]);
        }
    }
}
int main(int argc,char **argv){
    assert(argc>=2);
    int radius=atoi(argv[1]);assert(0<=radius&&radius<=9);
    const bool prune=(argc>3&&atoi(argv[3])==1);
    int power=argc>2?atoi(argv[2]):25;assert(power>=10&&power<=28);
    for(int i=1;i<=int(full);i++){
        if(__builtin_popcount(i)==3)tlist[ntotal++]=i;
        if(__builtin_popcount(i)==5)key5[i]=rnd8();
    }
    for(I i=1;i<=full;i++)if(__builtin_popcount(i)==6)
        ALL(y,i)key6[i]^=key5[i^LO(y)];
    assert(ntotal==286);
    int v,s=0;
    while(scanf("%d",&v)==1){
        assert(v>0&&v<=8191&&__builtin_popcount(v)==5);s++;
        initial[v/64]|=U(1)<<(v%64);
    }
    assert(s==90&&unpack8(0).size()==90);
    slots.resize(size_t(1)<<power);
    size_t firstID=0,stopID=1;record8(0,0);
    origin=clock();fprintf(stderr,"radius %d, future-clique pruning %d\n",radius,(int)prune);
    for(distNow=0;distNow<=radius;distNow++){
        memset(tot,0,sizeof tot);
        for(size_t k=firstID;k<stopID;k++){
            Mask path=words[k];auto row=unpack8(path);
            evaluate(row,nullptr);
            // A flip creates only facets of one 6-label clique, so at most
            // two members of a bipartite selection can be gained per step.
            if(distNow<radius&&(!prune||pack(goal-2*(radius-distNow)))){
                ++tot[11];generate8(path);
            }
            if((k+1)%500000==0){
                fprintf(stderr,"within %d evaluated %zu of %zu queue %zu clock %.3f\n",
                        distNow,k+1,stopID,words.size(),(double)(clock()-origin)/CLOCKS_PER_SEC);
                fflush(stderr);
            }
        }
        fprintf(stderr,"distance %d",distNow);
        for(int z=0;z<=11;z++){fprintf(stderr," %d=%lld",z,tot[z]);last[z]+=tot[z];}
        fprintf(stderr," next %zu clock %.3f\n",words.size()-stopID,(double)(clock()-origin)/CLOCKS_PER_SEC);
        fflush(stderr);
        firstID=stopID;stopID=words.size();
    }
    fprintf(stderr,"total %zu survived %lld limit %lld\n",words.size(),last[8],last[10]);
    return last[10]?2:(last[8]?1:0);
}
