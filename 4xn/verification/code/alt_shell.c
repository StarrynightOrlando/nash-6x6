/* Alternative 4x7 audit. Grow shellings (geometrically ordered prefixes)
   of the visible ball, hash unordered patches, use odd-edge covers.
   No source or object code from screen.c or orient.c. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t Bits;
#define sizeB(x) __builtin_popcountll(x)
#define one(k) (UINT64_C(1)<<(k))
static inline int popindex(Bits *x) {
    int k=__builtin_ctzll(*x);
    *x &= *x-1;
    return k;
}
enum { TABLE=1<<19 };
static Bits table[TABLE],linkage[40],incident[1024];
static int stamps[TABLE],serial;
static int degree[10],cell[45],n,base[40],source,row,cap,missing0;
static long long prefixCount,tests,good;
static int dump;
static FILE *output;
static void allSubsets(Bits A,Bits choices,int slack){
    if(!slack){
        assert(sizeB(A)==34);
        assert(fwrite(&A,sizeof(A),1,output)==1);
        good++;return;
    }
    while(sizeB(choices)>=slack){
        int v=popindex(&choices);
        allSubsets(A^one(v),choices,slack-1);
    }
}
static int pairs[2048][6],edgekey[55];

static int seen(Bits x) {
    unsigned h=(x*UINT64_C(11400714819323198485))>>(64-19);
    for(int k=0;k<TABLE;k++) {
        if(stamps[h]!=serial){stamps[h]=serial;table[h]=x;return 0;}
        if(table[h]==x)return 1;
        h=(h+1)&(TABLE-1);
    }
    abort(); /* no silent overflow */
}
static Bits graph[44],at[55],excludes[44];
/* Any same-color clash gives an odd closed walk in the union of two
   root paths and an edge. Every deletion set must hit that union. */
static Bits conflict(Bits left){
    Bits ancestors[44],sign=0;
    int stack[44];
    while(left){
        int v=popindex(&left),top=1;
        stack[0]=v; ancestors[v]=one(v);
        Bits visited=one(v);
        while(top){
            int x=stack[--top];
            Bits reach=graph[x]&visited;
            if((sign>>x)&1)reach &=sign; else reach &= ~sign;
            if(reach)return ancestors[x]|ancestors[popindex(&reach)];
            Bits add=graph[x]&left;
            left^=add; visited|=add;
            if(!(sign&one(x)))sign|=add;
            while(add){
                int w=popindex(&add);
                ancestors[w]=ancestors[x]|one(w);
                stack[top++]=w;
            }
        }
    }
    return 0;
}
static int cover(Bits A,Bits forbid,Bits unmet,int slack){
    Bits options=0;
    if(unmet){
        Bits used=0,scan=unmet;
        int lower=0,shortest=100;
        while(scan){
            Bits t=at[popindex(&scan)]&~forbid;
            int d=sizeB(t);if(!d)return 0;
            if(d<shortest){shortest=d;options=t;}
            if(!(t&used)){used|=t;if(++lower>slack)return 0;}
        }
    }else{
        Bits cycle=conflict(A);
        if(!cycle){
            if(dump){allSubsets(A,A&~forbid,slack);return 0;}
            return 1;
        }
        options=cycle&~forbid;
    }
    if(slack<=0)return 0;
    while(options){
        int j=popindex(&options);
        if(cover(A^one(j),forbid,unmet&~excludes[j],slack-1))return 1;
        forbid|=one(j);
    }
    return 0;
}
static void test(void){
    assert(n>=34&&n<=44);
    ++tests;
    Bits occ[55]={0};
    for(int i=0;i<n;i++)for(int j=0;j<6;j++)occ[pairs[cell[i]][j]]|=one(i);
    int z=0,b=0;
    Bits used=0;
    for(int h=54;h>=0;h--){
        Bits w=occ[h];int k=sizeB(w);
        if(k%2==0)continue;
        if(!(used&w)){used|=w;if(++b>n-34)return;}
        int p=z++;while(p&&sizeB(at[p-1])>k){at[p]=at[p-1];--p;}at[p]=w;
    }
    for(int i=0;i<n;i++){
        graph[i]=0;excludes[i]=0;
        for(int j=0;j<i;j++)if(sizeB(cell[i]^cell[j])==2){
            graph[i]|=one(j);graph[j]|=one(i);
        }
    }
    for(int i=0;i<n;i++)assert(sizeB(graph[i])==4);
    for(int j=0;j<z;j++){
        Bits a=at[j];
        while(a)excludes[popindex(&a)]|=one(j);
    }
    if(cover(one(n)-1,0,one(z)-1,n-34)){
        ++good;
        printf("%d %d",source,row);
        for(int j=n-1;j>=0;j--)printf(" %d",cell[j]);
        puts("");
    }
}
static void patch(Bits A,Bits fringe,int labels,int extra,int restored){
    if(seen(A))return;
    ++prefixCount;
    int d=sizeB(labels),s=missing0+10-d+extra;
    if(s<=10 && (d<9 || (s<=5 && extra<=1))){
        int pass=1;
        for(int i=0;i<10;i++)if(degree[i]+((labels>>i)&1)<d){pass=0;break;}
        if(pass){
            n=0;
            Bits stay=(one(cap)-1)^A;
            while(stay)cell[n++]=base[popindex(&stay)];
            Bits seq=A;
            while(seq){
                int j=popindex(&seq);Bits border=linkage[j]&~A;
                while(border)cell[n++]=1024|(base[j]&base[popindex(&border)]);
            }
            assert(n==44-s);
            test();
        }
    }
    Bits scan=fringe;
    while(scan){
        int i=popindex(&scan),f=base[i];
        Bits seam=A&linkage[i];
        Bits B=A|one(i),newFringe=(fringe|linkage[i])&~B;
        if(sizeB(seam)==1){
            if(!(f&~labels)||d==9)continue;
            int fresh=__builtin_ctz(f&~labels);
            if(d+1>degree[fresh]+1)continue;
            int ok=1;
            for(int v=0;v<10;v++)if(degree[v]+1<d+1){ok=0;break;}
            if(ok)patch(B,newFringe,labels|f,extra,restored);
        }else if(sizeB(seam)==2){
            if(missing0+extra+2>10 || (d==9 && (extra>=1||missing0+extra+2>5)))continue;
            int a=popindex(&seam),b0=popindex(&seam);
            int edge=f&~(base[a]&base[b0]);
            assert(sizeB(edge)==2);
            if(incident[edge]&A)continue;
            /* The common edge of the two glued triangles goes interior. */
            int lost=f&base[a]&base[b0];
            assert(sizeB(lost)==2);
            int x=__builtin_ctz(lost),y=__builtin_ctz(lost^(1<<x));
            degree[x]--;degree[y]--;
            if(degree[x]+1>=d&&degree[y]+1>=d)
                patch(B,newFringe,labels,extra+1,restored|lost);
            degree[x]++;degree[y]++;
        }
    }
}
static void baseSearch(void){
    ++serial;
    memset(incident,0,sizeof incident);
    memset(degree,0,sizeof degree);
    for(int i=0;i<cap;i++){
        for(int j=0;j<6;j++)incident[edgekey[pairs[base[i]][j]]]|=one(i);
        linkage[i]=0;
        for(int j=0;j<cap;j++)if(sizeB(base[i]^base[j])==2)linkage[i]|=one(j);
        assert(sizeB(linkage[i])==4);
    }
    missing0=0;
    for(int a=0;a<10;a++)for(int b=0;b<a;b++){
        if(incident[one(a)|one(b)]){degree[a]++;degree[b]++;}
        else missing0++;
    }
    assert(cap==35-missing0);
    if(missing0>9)return;
    for(int f=cap-1;f>=0;f--)patch(one(f),linkage[f],base[f],0,0);
}
int main(int argc,char**argv){
    assert(argc==4 || argc==5);source=atoi(argv[1]);
    if(argc==5){dump=1;output=fopen(argv[4],"wb");assert(output);}
    int lo=atoi(argv[2]),hi=atoi(argv[3]);
    int k=0;
    for(int m=1;m<2048;m++)if(sizeB(m)==2)edgekey[k++]=m;
    assert(k==55);
    for(int m=1;m<2048;m++)if(sizeB(m)==4){
        k=0;
        for(int i=0;i<55;i++)if((edgekey[i]&m)==edgekey[i])pairs[m][k++]=i;
        assert(k==6);
    }
    char buf[1024];
    while(fgets(buf,sizeof buf,stdin)){
        char *p=buf;
        if(dump)source=(int)strtol(p,&p,10);
        row=(int)strtol(p,&p,10);
        if(row<lo||row>=hi)continue;
        n=0;
        while(1){
            int x=(int)strtol(p,&p,10);
            if(!x)break;
            assert(sizeB(x)==4&&x<2048&&n<44);
            cell[n++]=x;
        }
        if(dump){
            test();
            Bits end=0;
            assert(fwrite(&end,sizeof(end),1,output)==1);
        }
        else if(source==11){assert(n==44);test();}
        else{
            cap=n;assert(cap<=35);
            for(int i=0;i<cap;i++)base[i]=cell[i];
            baseSearch();
        }
    }
    if(dump)assert(fclose(output)==0);
    fprintf(stderr,"%lld %lld %lld\n",prefixCount,tests,good);
    return 0;
}
