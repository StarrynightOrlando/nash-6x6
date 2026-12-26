/* Verify every local upper bound WITHOUT the independent-set generator.
   It suffices to rule out the first even cardinality above the reported bound.
   Branch on odd cycles, then orient connected components of a bipartite graph.
   C17, compile with assertions. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#ifdef NDEBUG
#error Enable assertions
#endif
typedef uint64_t Mask;
#define BIT(i) (UINT64_C(1)<<(i))
#define NEXT(i) ((i)&((i)-1))
#define ONE(i) ((i)&(-(i)))
#define EACH(i,z) for(Mask i=(z);i;i=NEXT(i))
#define FIRST(i) __builtin_ctzll(i)
#define POP(i) __builtin_popcountll(i)

static int m,n,F[35],V,target,nt;
static int orient[35],par[1024][10];
static Mask all, adj[35],odd_link[45];
static int64_t stats[24];
static int line_no=0;
static Mask localcolors[35][2];
static int components;
static int value[1024],tmpchange;
static int16_t eq[1260][6];
static int neq;
static int put(int i,int p){
    assert(p==1||p==-1);
    if(value[i])return value[i]==p;
    value[i]=p;tmpchange=1;return 1;
}
static int impose(Mask A,Mask plus){
    memset(value,0,sizeof value);
    EACH(t,A){
        int i=FIRST(t);int f=F[i];
        int s=orient[i]*((plus&ONE(t))?1:-1);
        EACH(j,f)if(!put(f^ONE(j),s*par[f][FIRST(j)]))return 0;
    }
    do{
        tmpchange=0;
        for(int i=0;i<m;i++)for(int j=0;j<i;j++){
            int t=(1<<i)|(1<<j);
            int pos=0,neg=0;
            EACH(b,V^t){
                int d=value[t|ONE(b)]*par[t][FIRST(b)];
                if(d>0)pos|=ONE(b);
                if(d<0)neg|=ONE(b);
            }
            EACH(a,A){
                int h=F[FIRST(a)]&~t;
                if((h&pos)&&(h&neg))continue;
                int u=h&~(pos|neg);
                if(!u)return 0;
                if(POP(u)==1){
                    int sign=(h&pos)?-1:1;
                    if(!put(u|t,sign*par[t][FIRST(u)]))return 0;
                    if(sign>0)pos|=u;else neg|=u;
                }
            }
        }
        for(int i=0;i<neq;i++){
            int16_t *f=eq[i];
            int x[6];for(int j=0;j<6;j++)x[j]=value[f[j]];
            int d=x[0]*x[5]-x[1]*x[4]+x[2]*x[3];
            if(abs(d)==3)return 0;
            if(abs(d)==2){
                for(int j=0;j<6;j++)if(!x[j]&&x[5-j]){
                    int wanted=(j==1||j==4?1:-1)*x[5-j]*(d/2);
                    if(!put(f[j],wanted))return 0;
                }
            }
        }
    }while(tmpchange);
    return 1;
}
static int orient_all(Mask A,int r,Mask c){
    if(POP(c)>target/2)return 0;
    if(r==components){
        if(POP(c)!=target/2)return 0;
        stats[6]++;
        if(!impose(A,c))return 0;
        return 1;
    }
    if(orient_all(A,r+1,c|localcolors[r][0]))return 1;
    return r&&orient_all(A,r+1,c|localcolors[r][1]);
}
static Mask odd_cycle(Mask A){
    Mask rem=A,c[2]={0,0},path[35];components=0;
    while(rem){
        Mask a[2]={0,0};
        int root=FIRST(rem),q[35],head=0,tail=0;
        q[tail++]=root;path[root]=BIT(root);
        c[0]|=BIT(root);a[0]|=BIT(root);rem^=BIT(root);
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
            c[which^1]|=u;a[which^1]|=u;
            EACH(k,u){
                int y=FIRST(k);q[tail++]=y;path[y]=path[x]|BIT(y);
            }
        }
        localcolors[components][0]=a[0];localcolors[components][1]=a[1];components++;
    }
    return 0;
}
static int add_holes(Mask A,Mask choices){
    if(POP(A)==target){
        stats[5]++;
        assert(!odd_cycle(A));
        if(orient_all(A,0,0)){
            printf("survivor %d %d %d",m,line_no,target);
            EACH(i,A)printf(" %d",F[FIRST(i)]);
            puts("");return 1;
        }
        return 0;
    }
    int left=POP(A)-target;
    EACH(v,choices){
        if(POP(v)<left)break;
        if(add_holes(A^ONE(v),NEXT(v)))return 1;
    }
    return 0;
}
static int search(Mask A,Mask fixed){
    stats[0]++;
    int budget=POP(A)-target;
    if(budget<0)return 0;
    Mask prev=0,branch=0;
    for(int j=0;j<nt;j++){
        Mask g=odd_link[j];
        if((g&A)!=g)continue;
        g&=~fixed;
        if(!g)return 0;
        if(!(prev&g)){prev|=g;if(--budget<0)return 0;}
        if(!branch||POP(g)<POP(branch))branch=g;
    }
    stats[1]++;
    if(!branch){
        Mask bad=odd_cycle(A);
        if(!bad){stats[2]++;return add_holes(A,A&~fixed);}
        branch=bad&~fixed;
    }
    if(POP(A)==target)return 0;
    EACH(v,branch){
        if(search(A^ONE(v),fixed))return 1;
        fixed|=ONE(v);
    }
    return 0;
}
static void prepare(){
    assert(n>=5&&n<=35);
    all=BIT(n)-1;nt=0;
    Mask occ[1024]={};
    memset(adj,0,sizeof adj);
    for(int i=0;i<n;i++){
        int f=F[i];assert(f<=V&&POP(f)==4);
        for(int j=0;j<i;j++){
            assert(F[j]!=f);
            if(POP(f&F[j])==3){adj[i]|=BIT(j);adj[j]|=BIT(i);}
        }
        for(int s=f;s;s=(s-1)&f)occ[s]|=BIT(i);
    }
    for(int u=1;u<=V;u++){
        Mask z=occ[u];
        if(POP(u)==2&&POP(z)%2){
            EACH(a,z)assert(POP(adj[FIRST(a)]&z)==2);
            int j=nt++;
            while(j&&POP(odd_link[j-1])>POP(z)){odd_link[j]=odd_link[j-1];j--;}
            odd_link[j]=z;
        }
        if(POP(u)==3)assert(!z||POP(z)==2);
    }
    for(int i=0;i<n;i++)assert(POP(adj[i])==4);
    memset(orient,0,sizeof orient);orient[n-1]=1;
    Mask todo=BIT(n-1);
    while(todo){
        int i=FIRST(todo);todo=NEXT(todo);
        EACH(v,adj[i]){
            int k=FIRST(v);
            int h=-orient[i]*par[F[i]][FIRST(F[i]&~F[k])]*par[F[k]][FIRST(F[k]&~F[i])];
            if(orient[k])assert(orient[k]==h);
            else{orient[k]=h;todo|=BIT(k);}
        }
    }
    for(int i=0;i<n;i++)assert(orient[i]);
}
static void run(int d,const char*dir,int limit){
    m=d;V=(1<<m)-1;
    neq=0;
    for(int x=0;x<=V;x++){
        for(int j=0;j<m;j++)par[x][j]=POP(x>>(j+1))%2?-1:1;
        if(POP(x)==5){
            EACH(u,x){
                int i=0;assert(neq<1260);
                EACH(a,x^ONE(u))EACH(b,NEXT(a))eq[neq][i++]=ONE(u)|ONE(a)|ONE(b);
                assert(i==6);neq++;
            }
        }
    }
    char p[260],row[1024];snprintf(p,sizeof p,"%s/a%d.txt",dir,m);
    FILE *f=fopen(p,"rt");assert(f);
    int parts=(m==10)?4:1;FILE *val[4];
    for(int k=0;k<parts;k++){
        snprintf(p,sizeof p,"%s/v%d-%d.txt",dir,m,k);
        val[k]=fopen(p,"rt");assert(val[k]);
    }
    clock_t base=clock();
    line_no=0;memset(stats,0,sizeof stats);
    while(line_no<limit&&fgets(row,sizeof row,f)){
        n=0;
        for(char*q=strtok(row," \t\r\n");q;q=strtok(NULL," \t\r\n"))F[n++]=atoi(q);
        int id,nf,loss;int rs=fscanf(val[line_no%parts],"%d%d%d",&id,&nf,&loss);
        assert(rs==3&&id==line_no&&n==nf&&loss>=0&&loss<n);
        target=n-loss+2;
        assert(target%2==0);
        prepare();
        if(target<=n&&search(all,0)){stats[7]++;fflush(stdout);}
        line_no++;
        if(line_no%10000==0)fprintf(stderr,"verified %d %d: %lld %lld %lld %.2f sec\n",m,line_no,(long long)stats[0],(long long)stats[5],(long long)stats[6],(double)(clock()-base)/CLOCKS_PER_SEC);
    }
    fclose(f);
    for(int k=0;k<parts;k++)fclose(val[k]);
    fprintf(stderr,"finished %d %d: %lld states, %lld bipartite selections, %lld balanced, %lld unexcluded, %.2f sec\n",m,line_no,(long long)stats[0],(long long)stats[5],(long long)stats[6],(long long)stats[7],(double)(clock()-base)/CLOCKS_PER_SEC);
}
int main(int argc,char**argv){
    if(argc<2)return 2;
    for(int d=5;d<=10;d++)run(d,argv[1],argc>2?atoi(argv[2]):1000000000);
    return 0;
}
