/* fqscan: one-pass FASTQ provenance scanner (stdin, uncompressed FASTQ).
   usage: fqscan OUT_PREFIX [reservoir=20000] [head=5000] [tail=5000] [dupmod=16] [scaled=2000]
   writes OUT_PREFIX.stats.tsv, .lenhist.tsv, .qualhist.tsv, .sample.fq, .dupsample (none), .sketch.bin */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>
#define MAXL 1024
typedef struct { char *s,*q; uint64_t idx; int len; } rec_t;
static inline uint64_t mix(uint64_t z){ z+=0x9e3779b97f4a7c15ULL; z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; return z^(z>>31);}
static uint64_t hseq(const char*s,int n){ uint64_t h=1469598103934665603ULL; for(int i=0;i<n;i++){h^=(unsigned char)s[i]; h*=1099511628211ULL;} return mix(h^n);}
static char comp[256];
static uint64_t hrc(const char*s,int n){ uint64_t h=1469598103934665603ULL; for(int i=n-1;i>=0;i--){h^=(unsigned char)comp[(unsigned char)s[i]]; h*=1099511628211ULL;} return mix(h^n);}
static int cmpu(const void*a,const void*b){uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b;return x<y?-1:x>y;}
typedef struct {uint64_t *a; size_t n,cap;} vec;
static void push(vec*v,uint64_t x){ if(v->n==v->cap){v->cap=v->cap?v->cap*2:1<<16; v->a=realloc(v->a,v->cap*8); if(!v->a){perror("realloc");exit(2);} } v->a[v->n++]=x;}
static size_t uniq(vec*v){ if(!v->n) return 0; qsort(v->a,v->n,8,cmpu); size_t k=1; for(size_t i=1;i<v->n;i++) if(v->a[i]!=v->a[k-1]) v->a[k++]=v->a[i]; return k;}
static void setrec(rec_t*r,const char*s,const char*q,int n,uint64_t idx){ r->s=realloc(r->s,n+1); r->q=realloc(r->q,n+1); memcpy(r->s,s,n); r->s[n]=0; memcpy(r->q,q,n); r->q[n]=0; r->len=n; r->idx=idx;}
/* parse Illumina lane/tile from header: last 4 numeric colon fields of a token with >=4 colons */
static int illum(const char*h,long*lane,long*tile){
  const char*p=h+1; while(*p){ const char*e=p; int c=0; while(*e && *e!=' ' && *e!='\t'){ if(*e==':') c++; e++; }
    if(c>=4){ long f[16]; int nf=0; const char*t=p; char buf[64];
      while(t<e && nf<16){ const char*u=t; while(u<e && *u!=':') u++; int L=u-t; if(L>63)L=63; memcpy(buf,t,L); buf[L]=0; char*end; long v=strtol(buf,&end,10); f[nf++]= (end==buf)? -1 : v; t=u+1; }
      if(nf>=7 && f[1]>=0 && f[3]>=0 && f[4]>=0){ *lane=f[3]; *tile=f[4]; return 1; }
      if(nf>=5 && f[1]>=0 && f[2]>=0){ *lane=f[1]; *tile=f[2]; return 1; } }
    else if(c==2){ /* truncated tile:x:y names (e.g. @ERR10036268.1 2219:17289:70117) */
      char buf[64]; int L=0; const char*u=p; while(u<e && *u!=':') u++; L=u-p; if(L>0 && L<63){ memcpy(buf,p,L); buf[L]=0; char*end; long v=strtol(buf,&end,10); if(*end==0){ *lane=0; *tile=v; return 1; } } }
    p=e; while(*p==' '||*p=='\t') p++; }
  return 0; }
int main(int argc,char**argv){
  if(argc<2){fprintf(stderr,"usage\n");return 1;}
  const char*op=argv[1]; uint64_t M=argc>2?atoll(argv[2]):20000, H=argc>3?atoll(argv[3]):5000, T=argc>4?atoll(argv[4]):5000, DM=argc>5?atoll(argv[5]):16, SC=argc>6?atoll(argv[6]):2000;
  for(int i=0;i<256;i++){ comp[i]='N'; } comp['A']='T';comp['C']='G';comp['G']='C';comp['T']='A';comp['N']='N';
  uint64_t thr=UINT64_MAX/SC;
  char *l1=NULL,*l2=NULL,*l3=NULL,*l4=NULL; size_t c1=0,c2=0,c3=0,c4=0; ssize_t n1,n2,n3,n4;
  uint64_t n=0,bases=0,lenh[MAXL+1]={0},qh[128]={0},uniformq=0,ad_tru=0,ad_nex=0,ad_tru3=0,nN=0,merged=0,ill=0,trans=0,decr=0,badrec=0,polyG=0;
  long plane=-1,ptile=-1; uint64_t blocks=0; long long pspot=-1; uint64_t spot_named=0,spot_dec=0,spot_gap=0;
  rec_t *res=calloc(M,sizeof(rec_t)), *hd=calloc(H,sizeof(rec_t)), *tl=calloc(T,sizeof(rec_t));
  vec dup={0}, sk={0}; uint64_t rng=88172645463325252ULL;
  char firsthdr[512]={0};
  while((n1=getline(&l1,&c1,stdin))>0){
    n2=getline(&l2,&c2,stdin); n3=getline(&l3,&c3,stdin); n4=getline(&l4,&c4,stdin);
    if(n2<=0||n3<=0||n4<=0||l1[0]!='@'||l3[0]!='+'){badrec++; break;}
    while(n1>0&&(l1[n1-1]=='\n'||l1[n1-1]=='\r')) l1[--n1]=0;
    while(n2>0&&(l2[n2-1]=='\n'||l2[n2-1]=='\r')) l2[--n2]=0;
    while(n4>0&&(l4[n4-1]=='\n'||l4[n4-1]=='\r')) l4[--n4]=0;
    int L=(int)n2; if(n4!=n2){badrec++;}
    if(n==0){ strncpy(firsthdr,l1,511); }
    for(int i=0;i<L;i++) l2[i]=toupper((unsigned char)l2[i]);
    bases+=L; lenh[L>MAXL?MAXL:L]++;
    int u=1; for(int i=0;i<(int)n4;i++){ unsigned char c=l4[i]; if(c<128) qh[c]++; if(i&&l4[i]!=l4[0]) u=0;} uniformq+=u;
    char*a=memmem(l2,L,"AGATCGGAAGAGC",13); if(a){ad_tru++; }
    if(memmem(l2,L,"CTGTCTCTTATA",12)) ad_nex++;
    if(L>=10 && memmem(l2+L-10,10,"AGATCGGAAG",10)==NULL && L>=13 && memmem(l2+L-13,13,"AGATCGGAAGAGC",13)) ad_tru3++;
    if(L>=20 && memmem(l2+L-20,20,"GGGGGGGGGGGGGGGGGGGG",20)) polyG++;
    for(int i=0;i<L;i++) if(l2[i]=='N') nN++;
    { const char*p=l1+1; if(!strncmp(p,"M_",2)||!strncmp(p,"MT_",3)) merged++; else { const char*sp=strchr(l1,' '); if(sp&&(!strncmp(sp+1,"M_",2)||!strncmp(sp+1,"MT_",3))) merged++; } }
    { const char*d=strchr(l1,'.'); const char*sp=strchr(l1,' '); if(d && (!sp||d<sp) && isdigit((unsigned char)d[1])){ long long v=atoll(d+1); spot_named++; if(pspot>=0){ if(v<pspot) spot_dec++; else if(v!=pspot+1) spot_gap++; } pspot=v; } }
    long lane,tile; if(illum(l1,&lane,&tile)){ ill++; if(plane<0){blocks=1;} else if(lane!=plane||tile!=ptile){ trans++; blocks++; if(lane<plane||(lane==plane&&tile<ptile)) decr++; } plane=lane; ptile=tile; }
    uint64_t h1=hseq(l2,L); if(h1%DM==0) push(&dup,h1);
    uint64_t h2=hrc(l2,L); uint64_t hc=h1<h2?h1:h2; if(hc<thr) push(&sk,hc);
    if(n<H) setrec(&hd[n],l2,l4,L,n);
    setrec(&tl[n%T],l2,l4,L,n);
    if(n<M) setrec(&res[n],l2,l4,L,n); else { rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; uint64_t j=rng%(n+1); if(j<M) setrec(&res[j],l2,l4,L,n); }
    n++;
  }
  uint64_t dupk=dup.n, dupu=uniq(&dup); size_t sku=uniq(&sk);
  char fn[4096]; FILE*f;
  snprintf(fn,sizeof fn,"%s.stats.tsv",op); f=fopen(fn,"w");
  uint64_t mn=0,mx=0; for(int i=0;i<=MAXL;i++) if(lenh[i]){ if(!mn&&i) mn=i; mx=i; }
  fprintf(f,"reads\t%lu\nbases\t%lu\nmin_len\t%lu\nmax_len\t%lu\nuniform_qual_reads\t%lu\nadapter_truseq13\t%lu\nadapter_truseq13_at3p\t%lu\nadapter_nextera12\t%lu\npolyG20_3p\t%lu\nN_bases\t%lu\nmerged_prefix\t%lu\nillumina_named\t%lu\ntile_transitions\t%lu\ntile_decreases\t%lu\ntile_blocks\t%lu\ndup_sampled\t%lu\ndup_distinct\t%lu\nsketch_hashes\t%zu\nbad_records\t%lu\nspot_named\t%lu\nspot_decreases\t%lu\nspot_gaps\t%lu\nfirst_header\t%s\n",
    n,bases,mn,mx,uniformq,ad_tru,ad_tru3,ad_nex,polyG,nN,merged,ill,trans,decr,blocks,dupk,dupu,sku,badrec,spot_named,spot_dec,spot_gap,firsthdr);
  fclose(f);
  snprintf(fn,sizeof fn,"%s.lenhist.tsv",op); f=fopen(fn,"w"); for(int i=0;i<=MAXL;i++) if(lenh[i]) fprintf(f,"%d\t%lu\n",i,lenh[i]); fclose(f);
  snprintf(fn,sizeof fn,"%s.qualhist.tsv",op); f=fopen(fn,"w"); for(int i=33;i<128;i++) if(qh[i]) fprintf(f,"%d\t%lu\n",i,qh[i]); fclose(f);
  snprintf(fn,sizeof fn,"%s.sketch.bin",op); f=fopen(fn,"wb"); fwrite(sk.a,8,sku,f); fclose(f);
  snprintf(fn,sizeof fn,"%s.sample.fq",op); f=fopen(fn,"w");
  uint64_t nh=n<H?n:H, nt=n<T?n:T, nr=n<M?n:M;
  for(uint64_t i=0;i<nh;i++) fprintf(f,"@H_%lu\n%s\n+\n%s\n",hd[i].idx,hd[i].s,hd[i].q);
  for(uint64_t i=0;i<nr;i++) fprintf(f,"@R_%lu\n%s\n+\n%s\n",res[i].idx,res[i].s,res[i].q);
  for(uint64_t i=0;i<nt;i++){ rec_t*r=&tl[(n-nt+i)%T]; fprintf(f,"@T_%lu\n%s\n+\n%s\n",r->idx,r->s,r->q);} 
  fclose(f);
  return badrec?3:0; }
