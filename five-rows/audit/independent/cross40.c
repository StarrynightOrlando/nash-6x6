/* Alternative 40-pair sweep: all starts, no
   min-index shell anchoring; exact subset visited hash set, all new
   six-cliques built directly from final facets. C17 -O3 -UNDEBUG. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#ifdef NDEBUG
#error Enable assertions
#endif
typedef uint32_t Bits;
typedef uint64_t Mask;
#define COUNT __builtin_popcount
#define INDEX __builtin_ctz
#define EACH(i,z) for(Bits i=(z);i;i&=(i-1))
#define BIT(i) (1u<<(i))
#define BOTTOM(i) ((i)&(-(i)))
#define FORSET(i,z) for(Mask i=(z);i;i&=(i-1))
#define first __builtin_ctzll
#define bit(i) (UINT64_C(1)<<(i))
#define size __builtin_popcountll
static int M=11;
static Bits whole=2047,old=1023;
typedef struct { uint16_t faces[56];int n; } Table;
static int64_t stats[24];
static int signs[2048],face[2048],new_signs;
static int eSign[2048][11];
static int basis7[330],basis5[462],n7,n5;
typedef struct {uint16_t a[6];} Plucker;
static Plucker relations[11550];
static int ngp;
static void setup_signs(){
    for(Bits t=1;t<=whole;t++){
        for(int a=0;a<M;a++)eSign[t][a]=COUNT(t>>(a+1))&1?-1:1;
        if(COUNT(t)==5)basis5[n5++]=t;
        if(COUNT(t)==7)basis7[n7++]=t;
        if(COUNT(t)==8){
            for(Bits v=t;v;v=(v-1)&t)if(COUNT(v)==4){
                Bits rem=t^v;
                uint16_t *f=relations[ngp++].a;
                int s=0;EACH(x,rem)EACH(y,x&(x-1))f[s++]=v|BOTTOM(x)|BOTTOM(y);
                assert(s==6);
            }
        }
    }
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
    if(abs(sum)==M-5)return 0;
    if(abs(sum)==M-6&&last){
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


/* Separately form the link signature Upper_i from the verified local atlas.
   The 64-bit key may collide. Use the smallest lower bound on omitted facets. */
static Mask seedkey[16][16][12],stored[524288],sts[11];
static int8_t minlost[524288];
static int mx[11];
static int getplace(Mask z){
    unsigned i=z&524287;
    while(minlost[i]>=0&&stored[i]!=z)i=(i+1)&524287;
    return (int)i;
}
static void makeatlas(const char *dir){
    Mask s=62931273;
    for(int x=0;x<16;x++)for(int y=0;y<=x;y++)for(int h=1;h<12;h++){
        s^=s<<13;s^=s>>7;s^=s<<17;
        seedkey[x][y][h]=seedkey[y][x][h]=s;
    }
    memset(minlost,-1,sizeof minlost);
    int expected[]={0,0,0,0,0,1,2,5,37,1143,162246};
    int hashes=0;
    for(int m=5;m<=10;m++){
        char name[256],line[2048];
        int parts=m==10?4:1;
        FILE *g[4];
        for(int i=0;i<parts;i++){
            snprintf(name,sizeof name,"%s/v%d-%d.txt",dir,m,i);
            g[i]=fopen(name,"rt");assert(g[i]);
        }
        snprintf(name,sizeof name,"%s/a%d.txt",dir,m);
        FILE *f=fopen(name,"rt");assert(f);
        int row=0;
        while(fgets(line,sizeof line,f)){
            int a=0,occ[10]={0},cnt[1024]={0};
            for(char*p=strtok(line," \r\t\n");p;p=strtok(NULL," \r\t\n")){
                Bits z=atoi(p);a++;
                EACH(k,z){occ[INDEX(k)]++;EACH(y,k&(k-1))cnt[BOTTOM(k)+BOTTOM(y)]++;}
            }
            Mask val=0;
            for(int j=0;j<m;j++)for(int i=0;i<j;i++)
                val+=seedkey[occ[j]][occ[i]][cnt[BIT(i)|BIT(j)]];
            int id,b,e;
            int k=fscanf(g[row%parts],"%d%d%d",&id,&b,&e);
            assert(k==3&&id==row&&a==b&&e>=0&&e<b&&!((b-e)&1));
            int h=getplace(val);
            if(minlost[h]<0){hashes++;minlost[h]=e;stored[h]=val;}
            else if(minlost[h]>e)minlost[h]=e;
            row++;
        }
        assert(row==expected[m]);fclose(f);
        for(int i=0;i<parts;i++)fclose(g[i]);
    }
    assert(hashes==150549);
}
static Bits V0[2048][5];
static inline int independent_capacity(const Table *T){
    memset(sts,0,sizeof(sts));
    for(int i=0;i<T->n;i++){
        Bits *p=V0[T->faces[i]];
        for(int j=0;j<5;j++)sts[p[j]]|=bit(i);
    }
    int budget=5*(T->n-40);
    unsigned char degree[11][11];
    for(int y=1;y<11;y++)for(int x=0;x<y;x++){
        int n=size(sts[y]&sts[x]);if(n>14)return 0;
        degree[x][y]=degree[y][x]=n;
    }
    Mask vs[11]={0};
    for(int i=0;i<9;i++){
        Mask v=0;
        for(int j=i+1;j<10;j++){
           Mask w=0,u=sts[i]&sts[j];
           for(int k=j+1;k<11;k++){
              int m=size(u&sts[k]);if(m>8)return 0;
              v+=seedkey[degree[i][j]][degree[i][k]][m];
              w+=seedkey[degree[i][j]][degree[j][k]][m];
              vs[k]+=seedkey[degree[k][i]][degree[k][j]][m];
           }
           vs[j]+=w;
        }
        vs[i]+=v;
    }
    for(int i=10;i>=0;i--){
        int cost=minlost[getplace(vs[i])];
        if(cost<0||cost>budget)return 0;
        budget-=cost;
        mx[i]=(size(sts[i])-cost)/2;
    }
    return 1;
}
static int admissible(Mask A){
    for(int i=0;i<11;i++)if(size(sts[i]&A)>mx[i])return 0;
    return 1;
}

static Mask Adj[56],current;
static int target=40;
static int stable(Mask avail,Mask selected,int remaining,int second){
    if(remaining==0){
        if(!admissible(selected))return 0;
        if(second)return 1;
        return stable(current^selected,0,target/2,1);
    }
    if(size(avail)<remaining)return 0;
    int order[56],bound[56],m=0,c=0;
    for(Mask uncolored=avail;uncolored;){
        c++;
        Mask set=uncolored;
        while(set){
            int i=first(set);
            order[m]=i;bound[m++]=c;
            uncolored^=bit(i);
            set&=Adj[i];
        }
        if(c+size(uncolored)<remaining)return 0;
    }
    for(int j=m-1;j>=0&&bound[j]>=remaining;j--){
        int x=order[j];
        avail^=bit(x);
        if(stable(avail&~Adj[x],selected|bit(x),remaining-1,second))return 1;
    }
    return 0;
}
static Mask prior[2048],excess[64];
static int compareU16(const void *p,const void *q){
    return *(const uint16_t*)p-*(const uint16_t*)q;
}
static void eligible(Table *T){
    int budget=T->n-target;
    if(budget<0)return;
    Mask twice=0,once=0;
    /* Build all six-cliques directly. */
    int count=0,surplus=0;
    for(int i=0;i<T->n;i++){
        Bits f=T->faces[i];
        EACH(t,whole^f)prior[f|BOTTOM(t)]|=bit(i);
    }
    for(int i=0;i<T->n;i++){
        Bits f=T->faces[i];
        EACH(t,whole^f){
            Bits q=f|BOTTOM(t);Mask r=prior[q];
            if(!r)continue;
            prior[q]=0;
            if(size(r)<3)continue;
            assert(!(twice&r));
            twice|=r&once;once|=r;
            surplus+=size(r)-2;
            assert(count<64);excess[count++]=r;
        }
    }
    if(surplus>2*budget||surplus>budget+size(twice))return;
    int alone=0;
    for(int i=0;i<count;i++){
        int r=size(excess[i]&~twice);
        if(r>2)alone+=r-2;
    }
    if(surplus+alone>2*budget)return;
    stats[3]++;
    if(!independent_capacity(T))return;
    stats[6]++;
    memset(Adj,0,sizeof Adj);
    for(int i=0;i<T->n;i++){
        for(int j=0;j<i;j++)if(COUNT(T->faces[i]&T->faces[j])==4){
            Adj[i]|=bit(j);Adj[j]|=bit(i);
        }
    }
    for(int i=0;i<T->n;i++)assert(size(Adj[i])==5);
    current=bit(T->n)-1;
    if(!stable(current,0,target/2,0))return;
    stats[4]++;
    if(!survives(T))return;
    stats[5]++;
    qsort(T->faces,T->n,sizeof(uint16_t),compareU16);
    printf("%d",T->n);
    for(int i=0;i<T->n;i++)printf(" %d",T->faces[i]);
    puts("");
}
static const unsigned SIZE=1u<<22;
static Mask visits[1u<<22];
static uint32_t epochs[1u<<22],epoch;
static unsigned entered;
static inline int newstate(Mask x){
    unsigned k=(unsigned)((x*UINT64_C(0xe4dd58b5e91b221f))>>42);
    while(epochs[k]==epoch){
        if(visits[k]==x)return 0;
        k=(k+1)&(SIZE-1);
    }
    visits[k]=x;epochs[k]=epoch;
    assert(++entered<SIZE-1000);
    return 1;
}
static Bits parent[42],cross[42][42];
static Mask links[1024],adj[42],all,blocked[42][32];
static int d[42][32],cost[42],nv,miss,cap[9];
static void check(Mask A,int n,int restored,int q){
    int needed=14+n;
    int initial=needed-2*q;
    for(int j=0;j<10;j++)if(cost[j]+3*size(links[BIT(j)]&A)<initial)return;
    Table t={0};
    FORSET(k,all^A)t.faces[t.n++]=parent[first(k)];
    FORSET(k,A){
        int i=first(k);
        FORSET(p,adj[i]&~A){
            t.faces[t.n++]=1024|cross[i][first(p)];
        }
    }
    assert(t.n==56-2*q);
    int deg[10]={0},labels[10]={0};
    for(int i=0;i<t.n;i++){
        Bits f=t.faces[i];
        EACH(v,f&old){int j=INDEX(v);deg[j]++;labels[j]|=f;}
    }
    int total=restored;
    for(int j=0;j<10;j++){
        int r=11-COUNT(labels[j]);
        int gap=needed-deg[j]-2*r;
        if(gap>0){
            int need=(gap+1)/2;
            if(need>q-r)return;
            total+=need;
        }
    }
    if(total>4*q)return;
    stats[2]++;eligible(&t);
}
static void visit(Mask A,Mask front,Bits touched,int n,int e){
    int holes=10-COUNT(touched);
    if(e+miss>8||n+holes+e+miss>20||!newstate(A))return;
    stats[0]++;
    int q=holes+miss+e;
    if(q<=8&&n<=cap[q]){stats[1]++;check(A,n,e,q);}
    if(n==12)return;
    FORSET(k,front){
        int x=first(k);
        int a=__builtin_ia32_pext_di(A,adj[x]);
        if(d[x][a]>3||blocked[x][a]&A)continue;
        Mask newA=A|bit(x);
        visit(newA,(front|adj[x])&~newA,touched|parent[x],n+1,e+(d[x][a]==3));
    }
}
static void generate(){
    memset(links,0,sizeof links);memset(adj,0,sizeof adj);memset(cost,0,sizeof cost);
    all=bit(nv)-1;
    for(int i=0;i<nv;i++){
        Bits f=parent[i];
        assert(COUNT(f)==5&&f<=old);
        EACH(t,f)cost[INDEX(t)]++;
        for(Bits x=f;x;x=(x-1)&f)links[x]|=bit(i);
        for(int j=0;j<i;j++)if(COUNT(f&parent[j])==4){
            cross[i][j]=cross[j][i]=f&parent[j];adj[i]|=bit(j);adj[j]|=bit(i);
        }
    }
    miss=0;for(int e=0;e<=1023;e++)if(COUNT(e)==2&&!links[e])miss++;
    assert(nv==42-2*miss);
    if(miss>8)return;
    for(int i=0;i<nv;i++){
        assert(size(adj[i])==5);
        for(Mask s=adj[i];s;s=(s-1)&adj[i]){
            Bits u=0;
            FORSET(t,s)u|=parent[i]&~parent[first(t)];
            int a=__builtin_ia32_pext_di(s,adj[i]);
            d[i][a]=COUNT(u);
            blocked[i][a]=links[u];
        }
    }
    epoch++;entered=0;
    for(int i=nv-1;i>=0;i--)visit(bit(i),adj[i],parent[i],1,0);
}
int main(int argc,char **argv){
    assert(argc>=2);
    makeatlas(argv[1]);
    for(Bits t=1;t<=2047;t++)if(COUNT(t)==5){
        int j=0;EACH(x,t)V0[t][j++]=INDEX(x);
    }
    int start=argc>2?atoi(argv[2]):0;
    int step=argc>3?atoi(argv[3]):1;
    int limit=argc>4?atoi(argv[4]):1000000;
    int lineno=-1;
    setup_signs();
    for(int z=0;z<=8;z++)cap[z]=(280+2*z)/11-14;
    char line[2048];int count=0;
    clock_t base=clock();
    while(fgets(line,sizeof line,stdin)){
        lineno++;
        if(lineno<start||(lineno-start)%step!=0)continue;
        if(count==limit)break;
        nv=0;
        for(char*p=strtok(line," \t\r\n");p;p=strtok(NULL," \t\r\n")){
            assert(nv<42);parent[nv++]=atoi(p);
        }
        if(!nv)continue;
        count++;generate();
        if(count%100==0){fprintf(stderr,"parents %d states %lld elapsed %.2f sec\n",count,(long long)stats[0],(double)(clock()-base)/CLOCKS_PER_SEC);fflush(stderr);}
    }
    fprintf(stderr,"finished parents %d",count);
    for(int i=0;i<7;i++)fprintf(stderr," %lld",(long long)stats[i]);
    fprintf(stderr," time %.2f sec\n",(double)(clock()-base)/CLOCKS_PER_SEC);
    return 0;
}
