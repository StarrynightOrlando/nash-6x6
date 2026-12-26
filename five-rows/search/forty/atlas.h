/* Signature of a vertex link. Any collision uses the least deletion bound. */
#pragma once
#include <cstdio>
#include <cassert>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>
#include <array>
namespace atlas {
using ull=uint64_t;
struct Index {
    static constexpr int size=1<<19;
    ull seed[16][16][12],key[size];
    int8_t minimum[size];
    int count=0,collides=0,improve=0;
    long long hits[128]={};
    static int hash(ull x){return (x^(x>>31))&(size-1);}
    int lookup(ull x){
        int i=hash(x);
        while(minimum[i]>=0&&key[i]!=x)i=(i+1)&(size-1);
        return i;
    }
    void add(ull x,int val){
        int i=lookup(x);
        if(minimum[i]<0){key[i]=x;minimum[i]=val;count++;}
        else{collides++;if(minimum[i]!=val)improve++;if(minimum[i]>val)minimum[i]=val;}
    }
    // Compute a signature for the whole link directly from its tetrahedra.
    void put(int cells,int *fac,int miss){
        ull st[10]={};
        for(int i=0;i<cells;i++){
            int x=fac[i];assert(std::popcount((unsigned)x)==4);
            for(;x;x&=x-1)st[__builtin_ctz(x)]|=1ull<<i;
        }
        ull val=0;
        for(int x=0;x<10;x++)for(int y=0;y<x;y++){
            int a=std::popcount(st[x]),b=std::popcount(st[y]),k=std::popcount(st[x]&st[y]);
            if(k){
                assert(a<16&&b<16&&k<12);
                val+=seed[a][b][k];
            }
        }
        add(val,miss);
    }
    void load(const char *dir){
        memset(minimum,-1,sizeof minimum);
        ull s=62931273;
        for(int i=0;i<16;i++)for(int j=0;j<=i;j++)for(int k=1;k<12;k++){
             s^=s<<13;s^=s>>7;s^=s<<17;
             seed[i][j][k]=seed[j][i][k]=s;
        }
        int expected[11]={0,0,0,0,0,1,2,5,37,1143,162246};
        char name[256],line[2048];
        for(int m=5;m<=10;m++){
           std::sprintf(name,"%s/a%d.txt",dir,m);
           FILE *f=std::fopen(name,"r");assert(f);
           int part=m==10?4:1;
           FILE *tab[4];
           for(int i=0;i<part;i++){
              std::sprintf(name,"%s/v%d-%d.txt",dir,m,i);
              tab[i]=std::fopen(name,"r");assert(tab[i]);
           }
           int id=0;
           while(fgets(line,sizeof line,f)){
              int fc[40],n=0;
              for(char *t=strtok(line," \r\t\n");t;t=strtok(NULL," \r\t\n"))fc[n++]=atoi(t);
              int ix,num,loss;
              int r=std::fscanf(tab[id%part],"%d%d%d",&ix,&num,&loss);
              assert(r==3&&ix==id&&n==num&&loss>=0&&loss<n&&(n-loss)%2==0);
              put(n,fc,loss);id++;
           }
           assert(id==expected[m]);
           for(int j=0;j<part;j++)std::fclose(tab[j]);
           std::fclose(f);
        }
        fprintf(stderr,"atlas %d entries, %d collisions with %d loss differences\n",count,collides,improve);
    }
    bool check(int n,unsigned *F,int u,int *mx,ull *st){
        for(int i=0;i<11;i++)st[i]=0;
        for(int i=0;i<n;i++){
            unsigned s=F[i];
            for(int j=0;j<5;j++){st[__builtin_ctz(s)]|=1ull<<i;s&=s-1;}
        }
        ull val[11]={};
        int d[11][11];
        for(int i=1;i<11;i++)for(int j=0;j<i;j++){
           int a=d[i][j]=std::popcount(st[i]&st[j]);
           if(a>=16)return false;
           // We only need the lower triangular part of d.
        }
        for(int i=2;i<11;i++)for(int j=1;j<i;j++){
            ull s=st[i]&st[j];
            if(!s)continue;
            int a=d[i][j];ull vi=0,vj=0;
            for(int k=0;k<j;k++){
               int t=std::popcount(s&st[k]);
               if(!t)continue;
               // In a valid 5-polytope the link of a triangle is a cycle on <=8 points.
               if(t>=12)return false;
               int b=d[i][k],c=d[j][k];
               vi+=seed[a][b][t];vj+=seed[a][c][t];
               val[k]+=seed[b][c][t];
            }
            val[i]+=vi;val[j]+=vj;
        }
        int budget=5*u;
        for(int i=0;i<11;i++){
            int w=minimum[lookup(val[i])];
            if(w<0){hits[125]++;return false;}
            int f=std::popcount(st[i]);
            mx[i]=(f-w)/2;
            if(mx[i]<0)return false;
            budget-=w;
        }
        hits[std::clamp(40+budget,0,119)]++;
        return budget>=0;
    }
} index;
}
