/* Independent terminal audit for each labeled eleven-point candidate.
   C17 with assertions. Reuse the C alternative's atlas only. No C++ code.
   Enumerate stable sets by reverse greedy coloring with bounds. For each
   admissible disjoint pair form a boundary orientation from the final facet.
   Check the rank-four signs by inscribing selected facets into supersets of
   one side of each linear cut, and by summing signed Plucker monomials.
   Use argv[1] for the independent atlas directory, argv[2] for 40 or 42.
   For 42 we test balanced orientations only, a weaker acceptance test is
   available separately in radon42.c. Output n, selection bit mask, n facets.
*/
#define main omitted_cross_main
#include "cross40.c"
#undef main

static uint16_t GP4[6930][6],Triples[165];
static int n4,nt;
static int pm[2048][11]; /* (-1)^(number of larger entries) */
static int theta[56],v4[2048];
static Mask subs[2048],*items;
static int ni,alloc,changes;
static uint64_t countBy[12];
static Table cells;
static int recorded;

static void initialize(void){
    for(Bits t=1;t<=2047;t++){
        for(int a=0;a<11;a++)pm[t][a]=1-2*(COUNT(t>>(a+1))&1);
        if(COUNT(t)==5){
            int j=0;EACH(b,t)V0[t][j++]=INDEX(b);
        }
        if(COUNT(t)==3)Triples[nt++]=t;
        if(COUNT(t)==6){
            for(Bits v=t;v;v=(v-1)&t)if(COUNT(v)==2){
                int j=0;Bits r=t^v;
                EACH(x,r)EACH(y,x&(x-1))GP4[n4][j++]=v|BOTTOM(x)|BOTTOM(y);
                assert(j==6);n4++;
            }
        }
    }
    assert(n4==6930&&nt==165);
}
static void build(void){
    memset(Adj,0,sizeof Adj);
    memset(subs,0,sizeof subs);
    for(int i=0;i<cells.n;i++){
        Bits f=cells.faces[i];assert(f<=2047&&COUNT(f)==5);
        for(int j=0;j<i;j++){
            assert(f!=cells.faces[j]);
            if(COUNT(f&cells.faces[j])==4){Adj[i]|=bit(j);Adj[j]|=bit(i);}
        }
        subs[f]|=bit(i);
        for(Bits r=whole^f;r;r=(r-1)&(whole^f))subs[r|f]|=bit(i);
    }
    memset(theta,0,sizeof theta);
    int queue[56],r=0,w=1;
    theta[cells.n-1]=-1;queue[0]=cells.n-1;
    while(r<w){
        int i=queue[r++];Bits f=cells.faces[i];
        assert(size(Adj[i])==5);
        FORSET(p,Adj[i]){
            int k=first(p);Bits g=cells.faces[k];
            int t=-theta[i]*pm[f][INDEX(f^ (f&g))]*pm[g][INDEX(g^(f&g))];
            if(theta[k])assert(theta[k]==t);
            else {theta[k]=t;queue[w++]=k;}
        }
    }
    assert(w==cells.n);
    if(target==40)assert(independent_capacity(&cells));
}
static int impose4(Bits i,int val){
    assert(val==1||val==-1);
    if(v4[i])return v4[i]==val;
    v4[i]=val;changes=1;return 1;
}
static int trial(Mask A,Mask firstClass){
    memset(v4,0,sizeof v4);
    FORSET(s,A){
        int j=first(s);
        int q=theta[j]*(firstClass&bit(j)?1:-1);
        Bits f=cells.faces[j];
        EACH(b,f)if(!impose4(f^BOTTOM(b),q*pm[f][INDEX(b)]))return 0;
    }
    for(;;){
        do {
            changes=0;
            for(int j=nt-1;j>=0;j--){
                Bits t=Triples[j],l=t,h=t,u=0;
                EACH(c,whole^t){
                    int q=v4[t|BOTTOM(c)]*pm[t][INDEX(c)];
                    if(q>0)l|=BOTTOM(c);
                    else if(q<0)h|=BOTTOM(c);
                    else u|=BOTTOM(c);
                }
                if(A&(subs[l]|subs[h]))return 0;
                EACH(b,u){
                    Bits z=BOTTOM(b);
                    int left=!!(A&subs[l|z]),right=!!(A&subs[h|z]);
                    if(left&&right)return 0;
                    if(left||right){
                        if(!impose4(t|z,(right-left)*pm[t][INDEX(b)]))return 0;
                        if(right)l|=z;else h|=z;
                    }
                }
            }
        }while(changes);
        countBy[6]++;
        for(int i=n4-1;i>=0;i--){
            const uint16_t *f=GP4[i];int v[6];
            for(int k=0;k<6;k++)v[k]=v4[f[k]];
            int p=v[0]*v[5]-v[1]*v[4]+v[2]*v[3];
            if(abs(p)==3)return 0;
            if(abs(p)==2)for(int k=0;k<6;k++)if(!v[k]&&v[5-k]){
                int t=(k==1||k==4?1:-1)*(p/2)*v[5-k];
                if(!impose4(f[k],t))return 0;
            }
        }
        if(!changes)return 1;
    }
}
static void remember(Mask x){
    countBy[8]++;
    if(target==40&&!admissible(x))return;
    if(ni==alloc){
        alloc=alloc?2*alloc:64;
        items=realloc(items,(size_t)alloc*sizeof(Mask));assert(items);
    }
    items[ni++]=x;countBy[1]++;
}
static void generate_all(Mask r,Mask chosen,int need){
    if(need==0){remember(chosen);return;}
    if(size(r)<need)return;
    int order[56],bound[56],q=0,g=0;
    for(Mask todo=r;todo;){
        ++g;
        /* each extracted clique supplies at most one element */
        for(Mask a=todo;a;){
            int i=63-__builtin_clzll(a);
            order[q]=i;bound[q]=g;q++;
            todo^=bit(i);a&=Adj[i];
        }
        if(g+size(todo)<need)return;
    }
    for(int j=q-1;j>=0&&bound[j]>=need;j--){
        int x=order[j];r^=bit(x);
        generate_all(r&~Adj[x],chosen|bit(x),need-1);
    }
}
static void test(void){
    build();
    ni=0;recorded=0;
    generate_all(bit(cells.n)-1,0,target/2);
    for(int i=1;i<ni;i++)for(int j=0;j<i;j++){
        Mask x=items[i],y=items[j];if(x&y)continue;
        countBy[3]++;
        if(!recorded){recorded=1;countBy[2]++;}
        if(!trial(x|y,y))continue;
        countBy[7]++;
        printf("%d %llu",cells.n,(unsigned long long)(x|y));
        for(int k=0;k<cells.n;k++)printf(" %d",cells.faces[k]);
        puts("");
    }
    assert(recorded);
}
static void counters(clock_t t){
    fprintf(stderr,"%.2f",(double)(clock()-t)/CLOCKS_PER_SEC);
    for(int i=0;i<9;i++)fprintf(stderr," %d=%llu",i,(unsigned long long)countBy[i]);
    fputs("\n",stderr);fflush(stderr);fflush(stdout);
}
int main(int argc,char **argv){
    assert(argc>=2);target=argc>2?atoi(argv[2]):40;
    assert(target==40||target==42);
    int limit=argc>3?atoi(argv[3]):1000000000;
    clock_t base=clock();
    if(target==40)makeatlas(argv[1]);
    initialize();
    char row[1024];
    while(countBy[0]<(uint64_t)limit&&fgets(row,sizeof row,stdin)){
        char *p=strtok(row," \r\t\n");assert(p);
        cells.n=atoi(p);assert(cells.n>=target&&cells.n<=56);
        for(int i=0;i<cells.n;i++){
            p=strtok(NULL," \r\t\n");assert(p);
            cells.faces[i]=atoi(p);
        }
        assert(!strtok(NULL," \r\t\n"));
        countBy[0]++;test();if(countBy[0]%5000==0)counters(base);
    }
    counters(base);
    return 0;
}
