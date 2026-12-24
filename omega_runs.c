#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
// L(X): longest interval in [X,2X] with omega(n) > log log n for all n.
// Segmented sieve: divide out primes <= sqrt(2X); remainder >1 is one more prime factor.
// omega capped at 5 (enough: log log n < 5 for n in range, and 5 > loglog; exact omega>=5 not needed).
static long long best=0,beststart=0,bestcount=0,run=0,runstart=0;
static long long starts[1000]; static int nstarts=0;
static void end_run(){
  if(run==0) return;
  if(run>best){ best=run; beststart=runstart; bestcount=1; nstarts=0; if(nstarts<1000)starts[nstarts++]=runstart; }
  else if(run==best){ bestcount++; if(nstarts<1000)starts[nstarts++]=runstart; }
  run=0;
}
int main(int argc,char**argv){
 long long X=atoll(argv[1]); long long chunk=atoll(argv[2]);
 int LIM=100000; char *is=malloc(LIM+1); memset(is,1,LIM+1);
 int primes[10000],np=0;
 for(int i=2;i<=LIM;i++) if(is[i]){primes[np++]=i; if((long long)i*i<=LIM) for(int j=i*i;j<=LIM;j+=i)is[j]=0;}
 unsigned char *om=malloc(chunk);
 uint32_t *rem=malloc(chunk*4);
 long long good=0;
 for(long long lo=X; lo<=2*X; lo+=chunk){
   long long hi=lo+chunk-1; if(hi>2*X)hi=2*X; long long len=hi-lo+1;
   memset(om,0,len);
   for(long long i=0;i<len;i++) rem[i]=(uint32_t)(lo+i);
   for(int i=0;i<np;i++){ long long p=primes[i]; if(p*p>2*X) break;
     long long s=(lo+p-1)/p*p;
     for(long long m=s;m<=hi;m+=p){ long long idx=m-lo; if(om[idx]>=5) continue; om[idx]++; uint32_t r=rem[idx]; do{r/=(uint32_t)p;}while(r%p==0); rem[idx]=r; }
   }
   for(long long i=0;i<len;i++){ long long n=lo+i; int w=om[i]+(rem[i]>1 && om[i]<5 ? 1:0);
     int ok;
     if(w>=5) ok=1; else if(w<=2) ok=0; else ok=(w>log(log((double)n)));
     if(ok){ good++; if(run==0)runstart=n; run++; }
     else end_run();
   }
   fprintf(stderr,"chunk %lld best_completed %lld cur_run %lld\n",lo,best,run); fflush(stderr);
 }
 end_run();
 printf("X=%lld L=%lld first_start=%lld maximal_runs=%lld good=%lld density=%.6f\n",X,best,beststart,bestcount,good,(double)good/(X+1));
 printf("starts:");
 for(int i=0;i<nstarts;i++) printf(" %lld",starts[i]);
 printf("\n");
 return 0;
}
