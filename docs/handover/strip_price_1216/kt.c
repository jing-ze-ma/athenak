#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static struct {char n[160]; double t; long c;} K[4096]; static int nk; static double t0; static int cur[64], sp;
static double now(void){struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec;}
static double st[64];
static void b(const char*n,uint64_t*id){int i; for(i=0;i<nk;i++) if(!strncmp(K[i].n,n,159)) break; if(i==nk&&nk<4096){strncpy(K[i].n,n,159);nk++;} *id=i; if(sp<64){cur[sp]=i; st[sp]=now(); sp++;}}
static void e(uint64_t id){if(sp>0){sp--; K[cur[sp]].t+=now()-st[sp]; K[cur[sp]].c++;}}
void kokkosp_init_library(const int a,const uint64_t v,const uint32_t c,void*d){}
void kokkosp_begin_parallel_for(const char*n,const uint32_t d,uint64_t*k){b(n,k);}
void kokkosp_end_parallel_for(const uint64_t k){e(k);}
void kokkosp_begin_parallel_reduce(const char*n,const uint32_t d,uint64_t*k){b(n,k);}
void kokkosp_end_parallel_reduce(const uint64_t k){e(k);}
void kokkosp_begin_parallel_scan(const char*n,const uint32_t d,uint64_t*k){b(n,k);}
void kokkosp_end_parallel_scan(const uint64_t k){e(k);}
void kokkosp_finalize_library(void){FILE*f=fopen("kernels.txt","w"); for(int i=0;i<nk;i++) fprintf(f,"%.6f %ld %s\n",K[i].t,K[i].c,K[i].n); fclose(f);}
