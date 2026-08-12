/* Lean deep check of the two conjectures (no Apery poset needed):
     (S)  sigma >= d            [Conjecture sigma]
     (R)  Theta >= sum_{i=1}^{d} lam(f_i)   for t >= e   [Conjecture R]        */
#include <stdio.h>
#include <string.h>
#ifndef MAXG
#define MAXG 34
#endif
#define BND (3*MAXG+8)
static unsigned char in_[BND+2];
static long long totd=0,fS=0,fR=0,cnt=0;
static int minS=1<<30,minR=1<<30;
static void process(int F,int m,int g)
{
    int c=F+1,n=c-g,e=0,t=0,x,a,d;
    static int PF[BND+2],pre[BND+2]; int npf=0;
    long long Lam=0,sig,Th,S1=0;
    cnt++; if(g==0)return;
    for(x=m;x<=F+m;x++){int dec=0; if(!in_[x])continue;
        for(a=m;a+a<=x;a++) if(in_[a]&&in_[x-a]){dec=1;break;} if(!dec)e++;}
    pre[0]=in_[0]?1:0; for(x=1;x<=F;x++) pre[x]=pre[x-1]+(in_[x]?1:0);
    for(x=1;x<=F;x++){int ok=1; if(in_[x])continue;
        for(a=m;a<=F-x;a++) if(in_[a]&&!in_[x+a]){ok=0;break;}
        if(ok){PF[npf++]=x; Lam+=pre[x];}}
    t=npf; d=t+1-e; if(d<1) return;
    totd++;
    sig=(long long)t*n-Lam; Th=Lam-g;
    if(sig<d) fS++; else if(sig-d<minS) minS=(int)(sig-d);
    for(x=0;x<d&&x<npf;x++) S1+=pre[PF[x]];
    if(Th<S1) fR++; else if(Th-S1<minR) minR=(int)(Th-S1);
}
static void rec(int F,int m,int g){int x,a; process(F,m,g); if(g==MAXG)return;
    for(x=F+1;x<=F+m;x++){int dec=0; if(x>BND)break; if(!in_[x])continue;
        for(a=m;a+a<=x;a++) if(in_[a]&&in_[x-a]){dec=1;break;}
        if(dec)continue; in_[x]=0; rec(x,(x==m)?m+1:m,g+1); in_[x]=1;}}
int main(void){
    memset(in_,1,sizeof(in_)); process(-1,1,0); in_[1]=0; rec(1,2,1);
    printf("genus <= %d : %lld semigroups, %lld with t >= e\n",MAXG,cnt-1,totd);
    printf("  Conjecture sigma : %lld failures (min slack %d)\n",fS,minS);
    printf("  Conjecture R     : %lld failures (min slack %d)\n",fR,minR);
    return 0;}
