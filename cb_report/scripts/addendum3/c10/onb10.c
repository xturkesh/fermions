// Universal model for (F_N): F^ = sum of weight-4 transvections on oriented unordered ONBs of F_2^N.
// Enumerate ONBs by BFS, build neighbour table (index | sign bit), run Lanczos from the basis vector e_0.
// usage: ./onb10 N nsteps
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#define MAXN 12
static int N, NK;
static int Ks[1000][4];
typedef struct { uint64_t a,b; } key_t2;
static uint16_t *onb;      // n * N
static key_t2 *keys;
static int32_t *htab; static uint64_t hmask;
static int64_t nonb=0, cap=0;
static inline key_t2 mkkey(const uint16_t *v){ key_t2 k; k.a=0;k.b=0; for(int i=0;i<N;i++){ if(i<6) k.a=(k.a<<10)|v[i]; else k.b=(k.b<<10)|v[i]; } return k; }
static inline uint64_t hsh(key_t2 k){ uint64_t h=k.a*0x9E3779B97F4A7C15ULL ^ (k.b+0x7F4A7C15ULL)*0xC2B2AE3D27D4EB4FULL; h^=h>>31; h*=0xD6E8FEB86659FD93ULL; h^=h>>29; return h; }
static int64_t lookup(key_t2 k){ uint64_t h=hsh(k)&hmask; while(htab[h]>=0){ int64_t j=htab[h]; if(keys[j].a==k.a && keys[j].b==k.b) return j; h=(h+1)&hmask; } return -1; }
static int64_t insert(const uint16_t *v, key_t2 k){ uint64_t h=hsh(k)&hmask; while(htab[h]>=0){ int64_t j=htab[h]; if(keys[j].a==k.a && keys[j].b==k.b) return j; h=(h+1)&hmask; }
  if(nonb>=cap){ fprintf(stderr,"cap exceeded\n"); exit(1);} memcpy(onb+nonb*N,v,N*sizeof(uint16_t)); keys[nonb]=k; htab[h]=(int32_t)nonb; return nonb++; }
static inline int nbr(const uint16_t *src, const int *K, uint16_t *dst){ // returns sign (+1/-1)
  uint16_t s=src[K[0]]^src[K[1]]^src[K[2]]^src[K[3]];
  for(int i=0;i<N;i++) dst[i]=src[i];
  for(int j=0;j<4;j++) dst[K[j]]^=s;
  int inv=0; // insertion sort with inversion parity
  for(int i=1;i<N;i++){ uint16_t x=dst[i]; int j=i-1; while(j>=0 && dst[j]>x){ dst[j+1]=dst[j]; j--; inv++; } dst[j+1]=x; }
  return (inv&1)?-1:1; }
int main(int argc,char**argv){ N=atoi(argv[1]); int nsteps=atoi(argv[2]);
  NK=0; for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)for(int c=b+1;c<N;c++)for(int d=c+1;d<N;d++){Ks[NK][0]=a;Ks[NK][1]=b;Ks[NK][2]=c;Ks[NK][3]=d;NK++;}
  // expected count |O_N(F_2)|/N!
  cap = (N==10)?6684672: (N==9)?130560 : (N==8)?4608 : (N==7)?288 : (N==6)?32 : (N==5)?6 : 700000000;
  cap += 16;
  uint64_t hs=1; while(hs < (uint64_t)cap*3) hs<<=1; hmask=hs-1;
  onb=malloc((size_t)cap*N*sizeof(uint16_t)); keys=malloc((size_t)cap*sizeof(key_t2)); htab=malloc(hs*sizeof(int32_t));
  for(uint64_t i=0;i<hs;i++) htab[i]=-1;
  uint16_t v[MAXN]; for(int i=0;i<N;i++) v[i]=1<<i; insert(v,mkkey(v));
  int32_t *nb = malloc((size_t)cap*NK*sizeof(int32_t)); if(!nb){fprintf(stderr,"no mem\n");return 1;}
  double t0=omp_get_wtime();
  for(int64_t i=0;i<nonb;i++){ uint16_t src[MAXN]; memcpy(src,onb+i*N,N*sizeof(uint16_t));
    for(int k=0;k<NK;k++){ uint16_t d[MAXN]; int sg=nbr(src,Ks[k],d); int64_t j=insert(d,mkkey(d)); nb[i*NK+k]=(int32_t)j | (sg<0?0x80000000:0); }
    if((i&0xFFFFF)==0) { fprintf(stderr,"i=%ld nonb=%ld t=%.0f\n",(long)i,(long)nonb,omp_get_wtime()-t0); }
  }
  fprintf(stderr,"N=%d ONBs=%ld  build time %.0f s\n",N,(long)nonb,omp_get_wtime()-t0);
  int64_t n=nonb; free(htab); free(keys);
  double *x=calloc(n,sizeof(double)),*y=calloc(n,sizeof(double)),*z=calloc(n,sizeof(double));
  x[0]=1.0; double beta=0; FILE*f=fopen("lanczos.txt","w");
  for(int it=0;it<nsteps;it++){
    #pragma omp parallel for schedule(static)
    for(int64_t i=0;i<n;i++){ double s=0; const int32_t *r=nb+i*NK; for(int k=0;k<NK;k++){ int32_t e=r[k]; double val=x[e&0x7FFFFFFF]; s+= (e<0)?-val:val; } z[i]=s; }
    double alpha=0;
    #pragma omp parallel for reduction(+:alpha)
    for(int64_t i=0;i<n;i++) alpha+=x[i]*z[i];
    double nrm=0;
    #pragma omp parallel for reduction(+:nrm)
    for(int64_t i=0;i<n;i++){ z[i]-=alpha*x[i]+beta*y[i]; nrm+=z[i]*z[i]; }
    nrm=sqrt(nrm);
    fprintf(f,"%.15g %.15g\n",alpha,nrm); fflush(f);
    if(it%10==0) fprintf(stderr,"it %d alpha %.6f beta %.6f t=%.0f\n",it,alpha,nrm,omp_get_wtime()-t0);
    if(nrm<1e-9) break;
    #pragma omp parallel for
    for(int64_t i=0;i<n;i++){ double t=x[i]; x[i]=z[i]/nrm; y[i]=t; }
    beta=nrm;
  }
  fclose(f); return 0; }
