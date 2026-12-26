/* Independent checker for a batch_lift certificate, C17, standard library.
   This does not read the geometric realizations or import any generator.
   Usage: liftcheck CLASSES.TXT PROOF.COV [--max40]
   The last option is conditional on a separate theorem E(5,6)<=40. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>
#include <errno.h>
#include <time.h>

typedef unsigned Mask;
typedef uint64_t U64;
typedef int8_t Sign;
enum {FULL=2047, N=2048, MAXSTATES=924,WORDS=15, WITNESS=6};
#define LOOP(a,m) for(Mask a=(m);a;a=(a&(a-1)))
#define LOW(x) ((x)&(-(x)))
#define BIT(i) (1u<<(i))
#define B64(i) (UINT64_C(1)<<((i)&63))
#define COUNT __builtin_popcount
#define COUNT64 __builtin_popcountll

static int record,conditional,states,proofline;
static long long stats[12];
static double starttime;
static FILE *pf;
static void fail(const char *msg){
    fprintf(stderr,"REJECTED at class %d, certificate line %d: %s\n",record,proofline,msg);
    exit(4);
}
#define REQUIRE(expr) do{if(!(expr))fail(#expr);}while(0)
static Mask three[165],five[462],six[462],seven[330];
static int16_t relations[11550][6];
static Sign signlast[N][11];
/* Sign of appending the given label then sorting. */
static inline int eps(Mask m,Mask bit){return signlast[m][__builtin_ctz(bit)];}
static void prepare(void){
    int a=0,b=0,c=0,d=0,k=0;
    for(Mask t=1;t<N;t++){
        for(int i=0;i<11;i++)signlast[t][i]=(COUNT(t>>(i+1))&1)?-1:1;
        switch(COUNT(t)){
            case 3:three[a++]=t;break;
            case 5:five[b++]=t;break;
            case 6:six[c++]=t;break;
            case 7:seven[d++]=t;break;
            case 8:
                for(Mask j=t;j;j=(j-1)&t)if(COUNT(j)==4){
                    int r=0;
                    LOOP(x,t^j)LOOP(y,x&(x-1))relations[k][r++]=j|LOW(x)|LOW(y);
                    REQUIRE(r==6);
                    k++;
                }
        }
    }
    REQUIRE(a==165&&b==462&&c==462&&d==330&&k==11550);
}
static Mask base[41];static int anchor[N],face[N];
static Sign K[N];
static int cmp(const void *p,const void *q){return *(const Mask*)p-*(const Mask*)q;}
static int readclass(FILE *in){
    char row[4096];
    if(!fgets(row,sizeof row,in)){REQUIRE(feof(in));return 0;}
    ++record;
    REQUIRE(strchr(row,'\n')||feof(in));
    Mask total=0;
    memset(anchor,0,sizeof anchor);memset(face,0,sizeof face);face[0]=1;
    char *s=row;
    if(record==1&&memcmp(row,"\xef\xbb\xbf",3)==0)s+=3;
    for(int j=0;j<40;j++){
        errno=0;char *e=NULL;long z=strtol(s,&e,10);
        REQUIRE(!errno&&e!=s&&z>0&&z<=FULL&&COUNT((Mask)z)==5&&!anchor[z]);
        Mask f=base[j]=(Mask)z;
        anchor[f]=1;total|=f;
        for(Mask x=f;x;x=(x-1)&f)face[x]=1;
        s=e;
    }
    REQUIRE(total==FULL&&strspn(s," \r\n\t")==strlen(s));
    qsort(base,40,sizeof(Mask),cmp);
    return 1;
}
static char row[4096],*payload;
static char token(void){
    REQUIRE(fgets(row,sizeof row,pf)!=NULL);proofline++;
    REQUIRE(strchr(row,'\n')||feof(pf));
    size_t i=strcspn(row,"\r\n");row[i]=0;
    REQUIRE(i>0);
    if(i>1){REQUIRE(row[1]==' '&&i>2);payload=row+2;}else payload=NULL;
    return row[0];
}
static Mask number(void){
    char *end;errno=0;
    REQUIRE(payload&&*payload);
    unsigned long v=strtoul(payload,&end,10);
    REQUIRE(!errno&&!*end&&v<=UINT_MAX);
    return (Mask)v;
}
static int changed;
static int exterior_bound=37;
static inline int assign(Sign *S, Mask i,int v){
    if(S[i])return S[i]==v;
    S[i]=(Sign)v;changed=1;return 1;
}
static int possible_k(void){
    memset(K,0,sizeof K);
    Mask start=base[0];
    int found=0;
    for(int i=0;i<40&&!found;i++)for(int j=i+1;j<40;j++)
        if(COUNT(base[i]^base[j])==2){start=base[i];found=1;break;}
    K[start|LOW(FULL^start)]=1;
    do{
        changed=0;
        for(int j=0;j<40;j++){
            Mask u=base[j];int side=0;
            LOOP(i,FULL^u){
                Mask a=LOW(i);int q=K[u|a]*eps(u,a);
                if(q){side=q;break;}
            }
            if(side)LOOP(i,FULL^u){
                Mask a=LOW(i);
                if(!assign(K,u|a,side*eps(u,a)))return 0;
            }
        }
        for(int i=0;i<330;i++){
            Mask w=seven[i],mayplus=w,mayminus=w;
            LOOP(v,w){
                Mask a=LOW(v);
                int sg=eps(w,a)*K[w^a];
                if(sg>0)mayminus^=a;
                else if(sg<0)mayplus^=a;
            }
            if(face[mayplus]||face[mayminus])return 0;
            LOOP(v,mayplus&mayminus){
                Mask a=LOW(v);
                if(face[mayplus^a]&&!assign(K,w^a,eps(w,a)))return 0;
                if(face[mayminus^a]&&!assign(K,w^a,-eps(w,a)))return 0;
            }
        }
        for(int j=0;j<11550;j++){
            /* Pair order ab, ac, ad, bc, bd, cd */
            const int16_t *f=relations[j];
            int x[6];for(int i=0;i<6;i++)x[i]=K[f[i]];
            int p=x[0]*x[5]-x[1]*x[4]+x[2]*x[3];
            if(p==3||p==-3)return 0;
            if(p==2||p==-2){
                for(int i=0;i<6;i++)if(!x[i]&&x[5-i]){
                    int u=i==1||i==4?1:-1;
                    if(!assign(K,f[i],x[5-i]*u*(p/2)))return 0;
                }
            }
        }
    }while(changed);
    return 1;
}
/* Scan each anchor separately. If all but one of its nonzero values are
   already known and have one sign, force the outstanding opposite sign. */
static int possible_signs(Sign *G,int count){
    do{
        changed=0;
        for(int i=0;i<165;i++){
            Mask t=three[i],positive=0,negative=0;
            LOOP(p,FULL^t){
                Mask a=LOW(p);int h=G[t|a]*eps(t,a);
                if(h<0)negative|=a;
                if(h>0)positive|=a;
            }
            for(int j=0;j<count;j++){
                Mask f=base[j]&~t;
                if(f&positive&&f&negative)continue;
                Mask unknown=f&~(positive|negative);
                if(!unknown)return 0;
                if(unknown&(unknown-1))continue;
                int s=(f&positive)?-1:1;
                if(!assign(G,t|unknown,s*eps(t,unknown)))return 0;
                if(s>0)positive|=unknown;else negative|=unknown;
            }
        }
    }while(changed);
    return 1;
}
typedef struct {uint8_t status[N];} Domain;
/* 0 impossible, 1 possible, 2 forced. */
static int gale(Domain *A){
    Sign g[N]={0},tmp[N];g[base[0]^LOW(base[0])]=1;
    if(!possible_signs(g,40))return 0;
    for(int i=0;i<462;i++){
        Mask f=five[i];int sum=0,p=0,m=0;
        LOOP(a,f){
            int d=g[f^LOW(a)]*eps(f,LOW(a));
            p|=(d>0);m|=(d<0);sum+=d;
        }
        if(abs(sum)==5){A->status[f]=2;continue;}
        if(!(p&&m)){
            for(int s=-1;s<=1;s+=2){
                if((p&&s<0)||(m&&s>0))continue;
                memcpy(tmp,g,sizeof tmp);base[40]=f;
                LOOP(a,f)tmp[f^LOW(a)]=s*eps(f,LOW(a));
                if(possible_signs(tmp,41)){A->status[f]=anchor[f]?2:1;break;}
            }
        }
        if(anchor[f]&&A->status[f]!=2)return 0;
    }
    return 1;
}
static int reduce(Domain *A){
    int again;
    do{
        again=0;
        for(int i=461;i>=0;i--){
            Mask t=six[i],opt=0;int q=0;
            LOOP(a,t){
                int c=A->status[t^LOW(a)];q+=c==2;
                if(c==1)opt|=LOW(a);
            }
            if(q>2||(q==1&&!opt))return 0;
            if(!opt)continue;
            if(q!=2&&(opt&(opt-1)))continue;
            int force=q==1?2:0;
            LOOP(a,opt)A->status[t^LOW(a)]=force;
            again=1;
        }
    }while(again);
    return 1;
}
static int extra[N],ys[MAXSTATES],dirs[MAXSTATES];
/* For every state i and seven-set w, inspect outside labels individually,
   using precisely the sign promised by the state when applicable. */
static U64 proof_bits[MAXSTATES][2][WITNESS];
static void graph(const Domain *A){
    states=0;memset(extra,0,sizeof extra);memset(proof_bits,0,sizeof proof_bits);
    for(int i=0;i<462;i++){
        Mask u=five[i],y=six[i];int p=0,m=0;
        LOOP(k,FULL^u){
            int s=K[u|LOW(k)]*eps(u,LOW(k));
            p|=s>0;m|=s<0;
        }
        extra[u]=!anchor[u]&&!(p&&m);
        int known=0,may=0;
        LOOP(k,y){
            Mask f=y^LOW(k);known+=anchor[f];may+=A->status[f]!=0;
        }
        if(known>=2||may<2)continue;
        for(int sign=-1;sign<=1;sign+=2)if(!K[y]||K[y]==sign){
            REQUIRE(states<MAXSTATES);
            ys[states]=y;dirs[states]=sign;
            for(int j=0;j<330;j++){
                Mask w=seven[j];
                int side=0;
                LOOP(k,w&~y){
                    Mask x=LOW(k),z=w^x;
                    int d=eps(w,x)*(z==y?sign:K[z]);
                    if(!d||(side&&side!=d)){side=0;break;}
                    side=d;
                }
                if(side)proof_bits[states][side>0][j/64]|=B64(j);
            }
            states++;
        }
    }
    stats[7]+=states;
}
static inline int conflict(int i,int j){
    if(i==j)return 0;
    if(ys[i]==ys[j])return 1;
    for(int k=0;k<WITNESS;k++){
        if((proof_bits[i][1][k]&proof_bits[j][0][k])||
           (proof_bits[i][0][k]&proof_bits[j][1][k]))return 1;
    }
    return 0;
}
static int live[MAXSTATES];
static int feasible(const Domain *A,int i){
    Mask t=ys[i];
    LOOP(v,t){
        Mask f=t^LOW(v);
        if(!anchor[f]&&A->status[f])return 1;
    }
    return 0;
}
typedef struct {U64 part[WORDS];} Bits;
static Bits E[MAXSTATES];
static int high;
static int independent(Bits A,int want){
    stats[9]++;
    if(want<=0)return 1;
    int order[MAXSTATES],rank[MAXSTATES],n=0,c=0;
    Bits left=A;
    while(1){
        Bits allowed=left;int position=0;int x=0;
        c++;
        for(;;){
            while(position<high&&!allowed.part[position])position++;
            if(position==high)break;
            int j=position*64+__builtin_ctzll(allowed.part[position]);
            order[n]=j;rank[n++]=c;
            left.part[position]^=B64(j);x++;
            for(int k=position;k<high;k++)allowed.part[k]&=E[j].part[k];
        }
        if(!x)break;
    }
    for(int k=n-1;k>=0&&rank[k]>=want;k--){
        int v=order[k];Bits remaining=A;
        A.part[v/64]^=B64(v);
        for(int j=0;j<high;j++)remaining.part[j]=A.part[j]&~E[v].part[j];
        if(independent(remaining,want-1))return 1;
    }
    return 0;
}
static int exact(int count,int target){
    if(target<=0)return 1;
    if(count<target)return 0;
    high=(count+63)/64;Bits A={0};memset(E,0,sizeof E);
    for(int i=0;i<count;i++){
        A.part[i/64]|=B64(i);
        for(int j=0;j<i;j++)if(conflict(live[i],live[j])){
            E[i].part[j/64]|=B64(j);
            E[j].part[i/64]|=B64(i);
        }
    }
    return independent(A,target);
}
static Domain levels[463];
static void node(int depth){
    char op=token();stats[4]++;
    REQUIRE(depth<=462);
    Domain *z=levels+depth;
    if(!reduce(z)){
        REQUIRE(op=='x'&&!payload);
        stats[2]++;return;
    }
    if(op=='s'){
        Mask f=number();
        REQUIRE(f>0&&f<=FULL&&COUNT(f)==5&&z->status[f]==1&&depth<462);
        levels[depth+1]=*z;levels[depth+1].status[f]=0;
        node(depth+1);
        levels[depth+1]=*z;levels[depth+1].status[f]=2;
        node(depth+1);
        stats[3]++;return;
    }
    int bonus=0,n=0;
    if(!conditional)for(int j=0;j<462;j++)bonus+=extra[five[j]]&&z->status[five[j]];
    REQUIRE(bonus<=exterior_bound);
    for(int i=0;i<states;i++)if(feasible(z,i))live[n++]=i;
    if(op=='c'){
        REQUIRE(payload&&strlen(payload)==(size_t)states);
        static int head[256],prev[MAXSTATES];int count=0;
        for(int j=0;j<256;j++)head[j]=-1;
        for(int i=0;i<n;i++){
            int u=live[i];unsigned c=(unsigned char)payload[u];
            REQUIRE(('a'<=c&&c<='z')||('A'<=c&&c<='Z'));
            if(head[c]==-1)count++;
            for(int v=head[c];v>=0;v=prev[v]){
                REQUIRE(conflict(u,v));stats[8]++;
            }
            prev[u]=head[c];head[c]=u;
        }
        REQUIRE(count+bonus<=exterior_bound);stats[5]++;return;
    }
    REQUIRE(op=='d'&&!payload);
    REQUIRE(!exact(n,exterior_bound+1-bonus));stats[6]++;
}
int main(int argc,char **argv){
    if(argc<3||argc>5||(argc>=4&&strcmp(argv[3],"--max40"))||(argc==5&&strcmp(argv[4],"--tight"))){
        fprintf(stderr,"usage: liftcheck CLASSES.TXT PROOF.COV [--max40 [--tight]]\n");return 2;
    }
    conditional=argc>=4;
    FILE *src=fopen(argv[1],"rt");pf=fopen(argv[2],"rt");
    REQUIRE(src&&pf);
    if(conditional){
        REQUIRE(token()=='!'&&payload&&strcmp(payload,"assume-E5x6-at-most-40")==0);
        printf("CONDITIONAL ON E(5,6)<=40\n");
        if(argc==5){
            REQUIRE(token()=='!'&&payload&&strcmp(payload,"exterior-at-most-35")==0);
            exterior_bound=35;printf("CHECKING EXTERIOR <=35\n");
        }
    }
    prepare();starttime=(double)clock()/CLOCKS_PER_SEC;
    while(readclass(src)){
        REQUIRE(token()=='@'&&number()==(unsigned)record);
        if(!possible_k()){
            REQUIRE(token()=='k'&&!payload);stats[0]++;continue;
        }
        memset(levels,0,sizeof(Domain));
        if(!gale(levels)||!reduce(levels)){
            REQUIRE(token()=='g'&&!payload);stats[1]++;continue;
        }
        graph(levels);node(0);
        if(record%1000==0){
            fprintf(stderr,"processed %d, %.2f sec\n",record,(double)clock()/CLOCKS_PER_SEC-starttime);
        }
    }
    REQUIRE(record>0&&fgetc(pf)==EOF&&feof(pf));
    REQUIRE(stats[4]==2*stats[3]+record-stats[0]-stats[1]);
    fclose(src);fclose(pf);
    printf("OK rows %d K-excluded %lld G-excluded %lld empty %lld splits %lld covers %lld exact %lld states %lld pair-checks %lld independent-nodes %lld seconds %.2f\n",record,stats[0],stats[1],stats[2],stats[3],stats[5],stats[6],stats[7],stats[8],stats[9],(double)clock()/CLOCKS_PER_SEC-starttime);
    return 0;
}

