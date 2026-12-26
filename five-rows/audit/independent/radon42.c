/* Separate verification of final shell candidates.  Uses no equal-colour
   requirement. Branch on excess clique size, then odd cycle obstructions.
   For each 42-subset retaining a bipartite graph test Radon cuts only. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>
typedef uint64_t Mask;
#define BIT(i) (UINT64_C(1)<<(i))
#define NEXT(i) ((i)&((i)-1))
#define ONE(i) ((i)&(-(i)))
#define EACH(i,z) for(Mask i=(z);i;i=NEXT(i))
#define FIRST(i) __builtin_ctzll(i)
#define POP(i) __builtin_popcountll(i)

static unsigned n,F[56],total=2047,target=42,ng,nt;
static Mask all, adj[56],groups[100],trilink[165],avoids[2048];
static int64_t stats[24],best=0;
static int line_no=0;
static int first_color_obstruction(Mask a){
    for(unsigned s=0;s<=total;s++)if(POP(s)==3){
        unsigned x=total^s;
        unsigned rest=NEXT(x);
        unsigned y=rest;
        while(y&& (a&(avoids[y]|avoids[x^y])))y=(y-1)&rest;
        if(!y)return s;
    }
    return -1;
}
static void assess(Mask A,Mask freepart){
    if(POP(A)==target){
        stats[5]++;
        if(first_color_obstruction(A)>=0)return;
        stats[6]++;
        printf("%u ",n);
        for(unsigned j=0;j<n;j++)printf("%u ",F[j]);
        printf("%llu\n",(unsigned long long)A);
        return;
    }
    int need=POP(A)-target;
    EACH(v,freepart){
        if(POP(v)<need)break;
        assess(A^ONE(v),NEXT(v));
    }
}
static Mask odd(Mask A){
    /* 2-colouring with tree paths represented by vertex sets. */
    Mask rem=A,c[2]={0,0},path[56];
    while(rem){
        int root=FIRST(rem),q[56],head=0,tail=0;
        q[tail++]=root;path[root]=BIT(root);
        c[0]|=BIT(root);rem^=BIT(root);
        while(head<tail){
            int x=q[head++],which=!!(BIT(x)&c[1]);
            Mask collide=c[which]&adj[x];
            if(collide){
                int y=FIRST(collide);
                Mask p=path[x]&path[y];
                int lca=-1;
                EACH(a,p){ int j=FIRST(a); if(path[j]==p){lca=j;break;} }
                assert(lca>=0);
                Mask cycle=(path[x]^path[y])|BIT(lca);
                assert((POP(cycle)&1)&&POP(cycle)>=3);
                return cycle;
            }
            Mask u=rem&adj[x];rem^=u;
            c[which^1]|=u;
            EACH(a,u){
                int y=FIRST(a);q[tail++]=y;path[y]=path[x]|BIT(y);
            }
        }
    }
    return 0;
}
static const int branches[7][7]={
 {1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1},{1,6,15,20,15,6,1}
};
static void explore(Mask A,Mask fixed){
    stats[0]++;
    int budget=POP(A)-target,paid=0,request=0,bestways=1000;
    if(budget<0)return;
    Mask twice=0,seen=0,take=0;
    for(unsigned j=0;j<ng;j++){
        Mask g=groups[j]&A;
        int k=POP(g)-2;
        if(k<=0)continue;
        Mask can=g&~fixed;
        int count=POP(can);
        if(k>count||k>budget)return;
        paid+=k;twice|=seen&can;seen|=can;
        int ways=branches[count][k];
        if(ways<bestways){take=can;request=k;bestways=ways;}
    }
    if(paid>2*budget||paid>budget+POP(twice))return;
    if(take){
        stats[1]++;
        for(Mask u=take;u;u=(u-1)&take)if(POP(u)==request){
            Mask until=BIT(63-__builtin_clzll(u))-1;
            explore(A^u,fixed|(until&take&~u));
        }
        return;
    }
    stats[2]++;
    Mask pack=0,br=0;
    for(unsigned j=0;j<nt;j++){
        if((A&trilink[j])!=trilink[j])continue;
        Mask cand=trilink[j]&~fixed;
        if(!cand)return;
        if(!(pack&cand)){pack|=cand;if(--budget<0)return;}
        if(!br||POP(cand)<POP(br))br=cand;
    }
    if(!br){
        Mask conflict=odd(A);
        if(!conflict){
            stats[4]++;
            assess(A,A&~fixed);
            return;
        }
        br=conflict&~fixed;
    }
    stats[3]++;
    if(POP(A)==target)return;
    EACH(a,br){
        explore(A^ONE(a),fixed);
        fixed|=ONE(a);
    }
}
static void prepare(){
    assert(n>=target&&n<=56);
    all=BIT(n)-1;ng=nt=0;
    Mask occ[2048]={};
    memset(adj,0,sizeof adj);
    for(unsigned i=0;i<n;i++){
        unsigned f=F[i];assert(f<=total&&POP(f)==5);
        for(unsigned j=0;j<i;j++){
            assert(F[j]!=f);
            if(POP(f&F[j])==4){adj[i]|=BIT(j);adj[j]|=BIT(i);}
        }
        for(unsigned s=f;s;s=(s-1)&f)occ[s]|=BIT(i);
        EACH(t,total^f)occ[f|ONE(t)]|=BIT(i);
    }
    avoids[0]=all;
    Mask once=0,twice=0;
    for(unsigned u=1;u<=total;u++){
        avoids[u]=avoids[NEXT(u)]&~occ[ONE(u)];
        Mask z=occ[u];
        if(POP(u)==6&&POP(z)>2){
            assert(!(z&twice)&&ng<100);
            twice|=z&once;once|=z;
            groups[ng++]=z;
        }
        if(POP(u)==3&&POP(z)%2){
            /* Confirm its induced cycles directly by degree two. */
            EACH(a,z)assert(POP(adj[FIRST(a)]&z)==2);
            trilink[nt++]=z;
        }
        if(POP(u)==4)assert(!z||POP(z)==2);
    }
    for(unsigned i=0;i<n;i++)assert(POP(adj[i])==5);
}
int main(int argc,char **argv){
#ifdef NDEBUG
#error Keep assertions enabled
#endif
    if(argc>1)target=atoi(argv[1]);
    clock_t base=clock();
    char row[2048];
    while(fgets(row,sizeof row,stdin)){
        char*tok=strtok(row," \t\r\n");if(!tok)continue;
        n=atoi(tok);assert(n<=56&&target>=2);
        for(unsigned i=0;i<n;i++){tok=strtok(NULL," \t\r\n");assert(tok);F[i]=atoi(tok);}
        assert(!strtok(NULL," \t\r\n"));
        line_no++;
        prepare();
        int64_t before=stats[5];
        explore(all,0);
        if(stats[5]-before>best)best=stats[5]-before;
        if(stats[5]>before)stats[7]++;
        if(line_no%500==0){fprintf(stderr,"processed %d candidates, %lld bipartite selections, %lld pass, %.2f sec\n",line_no,(long long)stats[5],(long long)stats[6],(double)(clock()-base)/CLOCKS_PER_SEC);fflush(stderr);}
    }
    fprintf(stderr,"rows %d target %u best %lld stats",line_no,target,(long long)best);
    for(int i=0;i<8;i++)fprintf(stderr," %lld",(long long)stats[i]);
    fprintf(stderr," %.2f sec\n",(double)(clock()-base)/CLOCKS_PER_SEC);
    return 0;
}
