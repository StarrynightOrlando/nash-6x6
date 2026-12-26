/* Independent audit of every catalogue layer used as a parent in the
   4-dimensional link atlas. No includes, canonical forms or files from the enumeration
   program other than its TEXT catalogue outputs. Compile C17 with -UNDEBUG.
   Enumerates shellable caps with unrestricted first facet, records all
   prefixes by their exact subsets. For retained extensions require an
   explicit isomorphism to a listed parent, or a fresh sign contradiction. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#ifdef NDEBUG
#error Enable assertions
#endif
typedef uint32_t Bits;
typedef uint64_t Big;
#define COUNT __builtin_popcount
#define INDEX __builtin_ctz
#define EACH(i,z) for(Bits i=(z);i;i&=(i-1))
#define BIT(i) (1u<<(i))
#define BOTTOM(i) ((i)&(-(i)))
#define SHAPES 410000
#define BUCKETS 1048576
typedef struct { uint16_t faces[42];uint8_t n,d[10][10];Big sig[10];int next; } Table;
static Table catalog[SHAPES];
static int buckets[BUCKETS],M,m,qmax,cap[30],maxcap,nrec;
static Bits whole,old;
static int64_t stats[24];
static int numbered[10],mapped[10];
static Bits possible[10],image[10],rhs[1024];
static Big graphAdj[42];
static int current_p;

static int geometric[SHAPES];
static int qtable[30],match[30];

static unsigned signature(Table *T){
    memset(T->d,0,sizeof T->d);
    for(int f=0;f<T->n;f++){
        Bits s=T->faces[f];
        EACH(a,s)EACH(b,s)T->d[INDEX(a)][INDEX(b)]++;
    }
    Big h=0;
    for(int i=0;i<M;i++){
        /* A commutative profile with separate edge and vertex multiplicities.
           Hashes only prefilter: agreement always needs an explicit bijection. */
        Big z=UINT64_C(0x9fe128f5672aec0d)*T->d[i][i];
        for(int j=0;j<M;j++)if(i!=j){
            int d=T->d[i][j];assert(d<=15);
            z+=(UINT64_C(1)<<(4*d));
        }
        T->sig[i]=z;
        Big t=(z^(z>>27))*UINT64_C(0xa18bdca1b0ef27b3);
        h+=(t^(t>>31))*UINT64_C(0x5949abdef0a2dddf);
    }
    return (h^(h>>23)^(h>>46))&(BUCKETS-1);
}
static int extend_map(const Table *T,const Table *Q,int d,Bits free_to){
    if(d==M){
        for(int i=0;i<T->n;i++){
            Bits f=0;EACH(j,T->faces[i])f|=image[INDEX(j)];
            if(!rhs[f])return 0;
        }
        return 1;
    }
    int u=numbered[d];
    EACH(z,possible[u]&free_to){
        int w=INDEX(z),j=0;
        for(;j<d;j++)if(T->d[u][numbered[j]]!=Q->d[w][mapped[j]])break;
        if(j!=d)continue;
        image[u]=BIT(w);mapped[d]=w;
        if(extend_map(T,Q,d+1,free_to^BIT(w)))return 1;
    }
    return 0;
}
static int equivalent(const Table *T,const Table *Q){
    if(T->n!=Q->n)return 0;
    for(int i=0;i<M;i++){
        Bits s=0;
        for(int j=0;j<M;j++)if(T->sig[i]==Q->sig[j])s|=BIT(j);
        if(!s)return 0;
        possible[i]=s;
        int j=i;
        for(;j&&COUNT(possible[numbered[j-1]])>COUNT(s);j--)numbered[j]=numbered[j-1];
        numbered[j]=i;
    }
    for(int j=0;j<Q->n;j++)rhs[Q->faces[j]]=1;
    int found=extend_map(T,Q,0,whole);
    for(int j=0;j<Q->n;j++)rhs[Q->faces[j]]=0;
    return found;
}
static int has_isomorphism(Table *T){
    unsigned k=signature(T);
    for(int j=buckets[k];j;j=catalog[j].next)if(equivalent(T,&catalog[j]))return j;
    return 0;
}

static int readtable(FILE *fp,Table*t){
    char row[800];if(!fgets(row,sizeof row,fp))return 0;
    char *p=row,*q;int n=0;
    for(;;){
        int v=(int)strtol(p,&q,10);
        if(p==q)break;
        p=q;assert(v>0&&COUNT((Bits)v)==4&&n<42);t->faces[n++]=(uint16_t)v;
    }
    t->n=n;return 1;
}
static int full_bipartite(const Table *t){
    int n=t->n;uint64_t colors[2]={1,0},seen=1;
    memset(graphAdj,0,sizeof graphAdj);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(COUNT(t->faces[i]&t->faces[j])==3){
        graphAdj[i]|=UINT64_C(1)<<j;graphAdj[j]|=UINT64_C(1)<<i;
    }
    for(int i=0;i<n;i++)assert(__builtin_popcountll(graphAdj[i])==4);
    int bip=1;uint64_t front=1;
    int side=0;
    while(front){
        Big all=0;
        for(Big p=front;p;p&=p-1)all|=graphAdj[__builtin_ctzll(p)];
        if(all&colors[side])bip=0;
        front=all&~seen;seen|=front;side^=1;colors[side]|=front;
    }
    assert(__builtin_popcountll(seen)==n);
    return bip;
}
static void load(char *name){
    FILE *p=fopen(name,"rt");assert(p);
    int bip=0;
    while(readtable(p,&catalog[nrec+1])){
        Table *t=&catalog[++nrec];
        assert(nrec+1<SHAPES);
        unsigned k=signature(t);t->next=buckets[k];buckets[k]=nrec;
        int q=0;
        for(int i=0;i<M;i++){
            assert(t->d[i][i]);
            for(int j=0;j<i;j++)q+=!t->d[i][j];
        }
        assert(t->n==M*(M-3)/2-q);
        qtable[q]++;
        int b=full_bipartite(t);
        if(t->n==42)bip+=b;
    }
    fclose(p);
    printf("layer %d: total %d, 42-facet bipartite %d\n",M,nrec,bip);fflush(stdout);
    assert(bip==0);
}
static int signs[1024],face[1024],new_signs;
static int eSign[1024][10];
/* At M=10 there are 210 six-sets and 210 four-sets. */
static int basis7[210],basis5[210],n7,n5;
typedef struct {uint16_t a[6];} Plucker;
static Plucker relations[4200];
static int ngp;
static void setup_signs(){
    for(Bits t=1;t<=whole;t++){
        for(int a=0;a<M;a++)eSign[t][a]=COUNT(t>>(a+1))&1?-1:1;
        if(COUNT(t)==4){ assert(n5<210); basis5[n5++]=t; }
        if(COUNT(t)==6){ assert(n7<210); basis7[n7++]=t; }
        if(COUNT(t)==7){
            for(Bits v=t;v;v=(v-1)&t)if(COUNT(v)==3){
                Bits rem=t^v;
                assert(ngp<4200);
                uint16_t *f=relations[ngp++].a;
                int s=0;EACH(x,rem)EACH(y,x&(x-1))f[s++]=v|BOTTOM(x)|BOTTOM(y);
                assert(s==6);
            }
        }
    }
    if(M==10)assert(n7==210&&n5==210&&ngp==4200);
}
static int put(Bits a,int v){
    if(signs[a])return signs[a]==v;
    signs[a]=v;new_signs=1;
    return 1;
}
static int not_monochrome(Bits f){
    int sum=0;Bits last=0;
    EACH(v,whole^f){
        int x=signs[f|BOTTOM(v)]*eSign[f][INDEX(v)];
        sum+=x;
        if(!x)last=BOTTOM(v);
    }
    if(abs(sum)==M-4)return 0;
    if(abs(sum)==M-5&&last){
        int wanted=sum>0?-1:1;
        return put(f|last,wanted*eSign[f][INDEX(last)]);
    }
    return 1;
}
static int positive_negative(Bits u){
    Bits safe[2]={u,u},free_set=0;
    EACH(x,u){
        int j=INDEX(x);
        Bits r=BOTTOM(x);
        int h=signs[u^r]*eSign[u][j];
        if(!h)free_set|=r;
        else safe[h>0?0:1]^=r;
    }
    if(face[safe[0]]||face[safe[1]])return 0;
    /* safe[0] may be negative; safe[1] may be positive. */
    EACH(v,free_set){
        Bits r=BOTTOM(v);
        if(face[safe[0]^r]&&!put(u^r,-eSign[u][INDEX(v)]))return 0;
        if(face[safe[1]^r]&&!put(u^r, eSign[u][INDEX(v)]))return 0;
    }
    return 1;
}
static int plucker_possible(const Plucker *p){
    const uint16_t *a=p->a;
    int v[6];
    for(int i=0;i<6;i++)v[i]=signs[a[i]];
    /* order ab,ac,ad,bc,bd,cd */
    int count=v[0]*v[5]-v[1]*v[4]+v[2]*v[3];
    if(abs(count)==3)return 0;
    if(abs(count)!=2)return 1;
    for(int i=0;i<6;i++)if(!v[i]&&v[5-i]){
        int u=(i==1||i==4)?1:-1;
        return put(a[i],u*v[5-i]*(count>0?1:-1));
    }
    return 1;
}
static int survives(const Table *T){
    memset(signs,0,sizeof signs);memset(face,0,sizeof face);face[0]=1;
    for(int i=0;i<T->n;i++){
        Bits t=T->faces[i];
        for(Bits s=t;s;s=(s-1)&t)face[s]=1;
    }
    Bits f=T->faces[0],x=BOTTOM(whole^f);
    signs[f|x]=1;
    do{
        new_signs=0;
        for(int i=0;i<T->n;i++){
            Bits t=T->faces[i];int dir=0;
            EACH(j,whole^t)if(signs[t|BOTTOM(j)]){
                dir=signs[t|BOTTOM(j)]*eSign[t][INDEX(j)];break;
            }
            if(dir)EACH(j,whole^t)if(!put(t|BOTTOM(j),dir*eSign[t][INDEX(j)]))return 0;
        }
        for(int j=0;j<n7;j++)if(!positive_negative(basis7[j]))return 0;
        for(int j=0;j<n5;j++)if(!face[basis5[j]]&&!not_monochrome(basis5[j]))return 0;
        for(int j=0;j<ngp;j++)if(!plucker_possible(relations+j))return 0;
    }while(new_signs);
    return 1;
}

static uint64_t visited[1u<<21]; /* n(parent)<=30 */
static Bits facet[30],around[1024],neigh[30],allf;
static uint8_t glue[30][32];static Bits reject[30][32];
static int n,qe;
static inline int gather(Bits x,Bits v){
    return __builtin_ia32_pext_si(x,v);
}
static void check(Bits chosen,int q,int restored){
    Table t={0}; (void)restored;
    EACH(a,allf^chosen)t.faces[t.n++]=facet[INDEX(a)];
    EACH(a,chosen)EACH(b,neigh[INDEX(a)]&~chosen){
        t.faces[t.n++]=BIT(m)|(facet[INDEX(a)]&facet[INDEX(b)]);
    }
    assert(t.n==M*(M-3)/2-q);
    stats[3]++;
    int id=has_isomorphism(&t);
    if(id){geometric[id]=1;stats[4]++;return;}
    stats[5]++;
    if(!survives(&t))return;
    fprintf(stderr,"Unmatched potential parent %d\n",current_p);
    for(int i=0;i<t.n;i++)fprintf(stderr,"%d ",t.faces[i]);fputc('\n',stderr);
    abort();
}
static void visit(Bits chosen,Bits front,Bits touched,int size,int rein){
    if(rein+qe>qmax)return;
    int holes=m-COUNT(touched);
    if(holes+size+rein+qe>maxcap+qmax)return;
    if(visited[chosen>>6]&(UINT64_C(1)<<(chosen&63)))return;
    visited[chosen>>6]|=UINT64_C(1)<<(chosen&63);
    stats[0]++;
    int q=holes+rein+qe;
    if(q<=qmax&&size<=cap[q]){stats[1]++;check(chosen,q,rein);}
    if(size>=maxcap)return;
    EACH(t,front){
        int i=INDEX(t);int y=gather(chosen,neigh[i]);
        if(reject[i][y]&chosen)continue;
        int d=glue[i][y];if(d>2)continue;
        visit(chosen|BIT(i),(front|neigh[i])&~(chosen|BIT(i)),touched|facet[i],size+1,rein+(d==2));
    }
}
static void generate(Table*t){
    n=t->n;assert(n<=27);allf=BIT(n)-1;
    memset(around,0,sizeof around);memset(neigh,0,sizeof neigh);
    memset(visited,0,n>6?(size_t)(1u<<(n-3)):8);
    for(int i=0;i<n;i++){
        Bits f=facet[i]=t->faces[i];
        for(Bits v=f;v;v=(v-1)&f)around[v]|=BIT(i);
        for(int j=0;j<i;j++)if(COUNT(f&facet[j])==3){neigh[i]|=BIT(j);neigh[j]|=BIT(i);}
    }
    qe=0;
    for(Bits e=0;e<=old;e++)if(COUNT(e)==2&&!around[e])qe++;
    if(qe>qmax)return;
    for(int i=0;i<n;i++){
        assert(COUNT(neigh[i])==4);
        for(Bits h=neigh[i];h;h=(h-1)&neigh[i]){
            Bits y=0;
            EACH(j,h)y|=facet[i]&~facet[INDEX(j)];
            int o=gather(h,neigh[i]);glue[i][o]=COUNT(y);reject[i][o]=around[y];
        }
    }
    for(int i=n-1;i>=0;i--)visit(BIT(i),neigh[i],facet[i],1,0);
}
int main(int argc,char **argv){
    if(argc!=4){puts("route M input.parents expanded.table");return 2;}
    M=atoi(argv[1]);m=M-1;assert(M>=6&&M<=10);
    old=BIT(m)-1;whole=BIT(M)-1;qmax=M*(M-5)/2;
    load(argv[3]);setup_signs();
    for(int k=0;k<=qmax;k++){
        cap[k]=M-4+((M==6?2:1)*k)/M;
        if(maxcap<cap[k])maxcap=cap[k];
    }
    FILE *p=fopen(argv[2],"rt");assert(p);Table t;
    if(M==10&&strstr(argv[2],"ten.txt")){
        char line[1024];int k=0;
        while(fgets(line,sizeof line,p)){
            char *c=strtok(line," \t\n\r");assert(atoi(c)==k);
            t.n=0;while((c=strtok(NULL," \t\n\r"))!=NULL)t.faces[t.n++]=atoi(c);
            int i=has_isomorphism(&t);
            assert(i&&!geometric[i]);geometric[i]=1;
            k++;
        }
        printf("external old 4-polytope catalogue covered with explicit isomorphisms: %d\n",k);
        assert(k==162004);return 0;
    }

    clock_t base=clock();
    while(readtable(p,&t)){
        ++current_p;generate(&t);
        if(current_p%50==0){printf("parents %d, checked %lld states, %lld sign checks, %.1f sec\n",current_p,(long long)stats[0],(long long)stats[5],(double)(clock()-base)/CLOCKS_PER_SEC);fflush(stdout);}
    }
    fclose(p);
    for(int j=1;j<=nrec;j++)if(geometric[j]){int q=M*(M-3)/2-catalog[j].n;match[q]++;}
    for(int j=0;j<=qmax;j++)if(qtable[j])printf("q=%d matches %d of %d\n",j,match[j],qtable[j]);
    for(int i=0;i<=qmax;i++)assert(match[i]==qtable[i]);
    printf("completed parents %d, states %lld, attempted %lld, viable %lld, isomorphic %lld, fresh contradiction %lld, time %.2f sec\n",current_p,(long long)stats[0],(long long)stats[1],(long long)stats[3],(long long)stats[4],(long long)stats[5],(double)(clock()-base)/CLOCKS_PER_SEC);
    return 0;
}
