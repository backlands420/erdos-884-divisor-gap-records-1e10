// Erdos 884: records of R(n)=T/(1+S) over n<=N. T<=S*H_{tau-1} (rigorous: sum of k consecutive gaps >= k^2/sum(1/g)) used for pruning.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>
typedef uint64_t u64; typedef uint32_t u32;
#define SEG (1u<<20)
static u32 *pr; static int npr; static double H[4000];
static int cmpu(const void*a,const void*b){u64 x=*(u64*)a,y=*(u64*)b;return x<y?-1:x>y;}
typedef struct { u64 n; double R; int tau; } Rec;
int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10); double seed=argc>2?atof(argv[2]):3.3257; double eps=1e-9;
  H[0]=0; for(int i=1;i<4000;i++) H[i]=H[i-1]+1.0/i;
  u32 lim=(u32)sqrt((double)N)+2; char*sv=calloc(lim+1,1); pr=malloc(4*(lim/2+10));
  for(u32 i=2;i<=lim;i++) if(!sv[i]){pr[npr++]=i; for(u64 j=(u64)i*i;j<=lim;j+=i) sv[j]=1;}
  u64 nseg=(N+SEG-1)/SEG; Rec**segrec=calloc(nseg,sizeof(Rec*)); int*segn=calloc(nseg,sizeof(int));
  #pragma omp parallel
  { u64*rem=malloc(8*SEG); u32*fp=malloc(4*SEG*10); unsigned char*fc=malloc(SEG); u64*pw=malloc(8*SEG*10);
    u64 *dv=malloc(8*4000);
    #pragma omp for schedule(dynamic,1)
    for(long long s=0;s<(long long)nseg;s++){
      u64 L=(u64)s*SEG+1; u64 len=SEG; if(L+len-1>N) len=N-L+1;
      for(u64 i=0;i<len;i++){rem[i]=L+i; fc[i]=0;}
      for(int q=0;q<npr;q++){ u32 p=pr[q]; if((u64)p*p>L+len-1) break;
        u64 st=((L+p-1)/p)*p; for(u64 m=st;m<L+len;m+=p){ u64 i=m-L; u64 v=rem[i]; u64 pp=1; while(v%p==0){v/=p;pp*=p;} rem[i]=v; fp[i*10+fc[i]]=p; pw[i*10+fc[i]]=pp; fc[i]++; } }
      Rec*lst=malloc(sizeof(Rec)*1000); int ln=0,cap=1000; double best=seed;
      for(u64 i=0;i<len;i++){
        u64 n=L+i; int k=fc[i]; // factor list
        u64 pfs[12],pws[12]; int kk=0; for(int t=0;t<k;t++){pfs[kk]=fp[i*10+t];pws[kk]=pw[i*10+t];kk++;} if(rem[i]>1){pfs[kk]=rem[i];pws[kk]=rem[i];kk++;}
        int tau=1; for(int t=0;t<kk;t++){ u64 pp=pws[t],p=pfs[t]; int e=0; while(pp>1){pp/=p;e++;} tau*=e+1; }
        if(tau<2 || H[tau-1]<best+0.0) continue;
        // divisors
        int cnt=1; dv[0]=1;
        for(int t=0;t<kk;t++){ u64 p=pfs[t],pp=pws[t]; int e=0; u64 x=pp; while(x>1){x/=p;e++;}
          int c0=cnt; u64 mult=1; for(int ex=1;ex<=e;ex++){ mult*=p; for(int j=0;j<c0;j++) dv[cnt++]=dv[j]*mult; } }
        qsort(dv,cnt,8,cmpu);
        double S=0; for(int j=0;j+1<cnt;j++) S+=1.0/(double)(dv[j+1]-dv[j]);
        double B=S*H[tau-1]/(1+S); if(B<best-eps) continue;
        double T=0; for(int a=0;a<cnt;a++) for(int b=a+1;b<cnt;b++) T+=1.0/(double)(dv[b]-dv[a]);
        double Rv=T/(1+S);
        if(Rv>best){ if(ln==cap){cap*=2;lst=realloc(lst,sizeof(Rec)*cap);} lst[ln].n=n;lst[ln].R=Rv;lst[ln].tau=tau;ln++; best=Rv; }
      }
      segrec[s]=lst; segn[s]=ln;
    }
  }
  double best=seed; 
  for(u64 s=0;s<nseg;s++) for(int j=0;j<segn[s];j++){ Rec*r=&segrec[s][j]; if(r->R>best){ best=r->R; printf("record n=%llu R=%.9f tau=%d\n",(unsigned long long)r->n,r->R,r->tau);} }
  return 0;
}
