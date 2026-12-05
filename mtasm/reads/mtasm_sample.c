/* mtasm fixed-seed FASTQ sampler (S11, docs/SAMPLER_opus.md). Compiled on first use by mtasm/reads/fastsample.py. stdin: plain 4-line FASTQ; stdout: kept records.
   keep(record) <=> blake2b(digest_size=8, data = "<seed>:" + read_name) read big-endian / 2^64 < frac
   Byte-identical to mtasm.reads.sample._filter_block (Python backend).
   usage: mtasm_sample SEED FRAC [STATSFILE]   exit 0 ok, 3 = input not regular 4-line FASTQ (caller falls back)
   BLAKE2b compression follows RFC 7693. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifdef __linux__
#include <fcntl.h>
#endif

static const uint64_t IV[8] = {0x6a09e667f3bcc908ULL,0xbb67ae8584caa73bULL,0x3c6ef372fe94f82bULL,0xa54ff53a5f1d36f1ULL,
  0x510e527fade682d1ULL,0x9b05688c2b3e6c1fULL,0x1f83d9abfb41bd6bULL,0x5be0cd19137e2179ULL};
static const uint8_t SIG[12][16] = {
 {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15},{14,10,4,8,9,15,13,6,1,12,0,2,11,7,5,3},
 {11,8,12,0,5,2,15,13,10,14,3,6,7,1,9,4},{7,9,3,1,13,12,11,14,2,6,5,10,4,0,15,8},
 {9,0,5,7,2,4,10,15,14,1,11,12,6,8,3,13},{2,12,6,10,0,11,8,3,4,13,7,5,15,14,1,9},
 {12,5,1,15,14,13,4,10,0,7,6,3,9,2,8,11},{13,11,7,14,12,1,3,9,5,0,15,4,8,6,2,10},
 {6,15,14,9,11,3,0,8,12,2,13,7,1,4,10,5},{10,2,8,4,7,6,1,5,15,11,9,14,3,12,13,0},
 {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15},{14,10,4,8,9,15,13,6,1,12,0,2,11,7,5,3}};
#define ROTR(x,n) (((x)>>(n))|((x)<<(64-(n))))
#define G(a,b,c,d,x,y) do{ v[a]=v[a]+v[b]+(x); v[d]=ROTR(v[d]^v[a],32); v[c]=v[c]+v[d]; v[b]=ROTR(v[b]^v[c],24); \
  v[a]=v[a]+v[b]+(y); v[d]=ROTR(v[d]^v[a],16); v[c]=v[c]+v[d]; v[b]=ROTR(v[b]^v[c],63);}while(0)
static uint64_t ld64(const uint8_t *p){uint64_t r=0;for(int i=7;i>=0;i--)r=(r<<8)|p[i];return r;}
static void compress(uint64_t h[8], const uint8_t blk[128], uint64_t t, int last){
  uint64_t v[16], m[16];
  for(int i=0;i<16;i++) m[i]=ld64(blk+8*i);
  for(int i=0;i<8;i++){v[i]=h[i];v[i+8]=IV[i];}
  v[12]^=t; if(last) v[14]=~v[14];
  for(int r=0;r<12;r++){const uint8_t*s=SIG[r];
    G(0,4,8,12,m[s[0]],m[s[1]]); G(1,5,9,13,m[s[2]],m[s[3]]); G(2,6,10,14,m[s[4]],m[s[5]]); G(3,7,11,15,m[s[6]],m[s[7]]);
    G(0,5,10,15,m[s[8]],m[s[9]]); G(1,6,11,12,m[s[10]],m[s[11]]); G(2,7,8,13,m[s[12]],m[s[13]]); G(3,4,9,14,m[s[14]],m[s[15]]);}
  for(int i=0;i<8;i++) h[i]^=v[i]^v[i+8];
}
/* blake2b-64 of (pre||name); returns digest bytes interpreted big-endian */
static uint64_t b2b8(const uint8_t *pre, size_t np, const uint8_t *name, size_t nn){
  uint64_t h[8]; uint8_t blk[128]; size_t fill=0; uint64_t t=0; size_t tot=np+nn, done=0;
  for(int i=0;i<8;i++) h[i]=IV[i];
  h[0]^=0x01010000ULL ^ 8ULL;
  if(tot==0){memset(blk,0,128);compress(h,blk,0,1);}
  while(done<tot){
    uint8_t c = done<np ? pre[done] : name[done-np];
    if(fill==128){t+=128;compress(h,blk,t,0);fill=0;}
    blk[fill++]=c; done++;
  }
  if(tot){memset(blk+fill,0,128-fill);t+=fill;compress(h,blk,t,1);}
  uint64_t x=h[0], r=0; /* digest bytes = little-endian bytes of h[0]; read big-endian */
  for(int i=0;i<8;i++){r=(r<<8)|(x&0xff);x>>=8;}
  return r;
}
/* Python bytes.split()/strip() whitespace is ASCII: space \t \n \r \v \f (bytes, not str: no 0x1c-0x1f) */
static int isbws(int c){return c==' '||c=='\t'||c=='\n'||c=='\r'||c=='\v'||c=='\f';}
static void strip(char **s, size_t *n){while(*n&&isbws((unsigned char)(*s)[0])){(*s)++;(*n)--;} while(*n&&isbws((unsigned char)(*s)[*n-1]))(*n)--;}

int main(int argc, char **argv){
  if(argc<3){fprintf(stderr,"usage: mtasm_sample SEED FRAC [STATS]\n");return 2;}
  char pre[64]; int np=snprintf(pre,sizeof pre,"%s:",argv[1]);
  double frac=strtod(argv[2],NULL);
#if defined(__linux__) && defined(F_SETPIPE_SZ)
  fcntl(0, F_SETPIPE_SZ, 1<<20);   /* bigger pipe from the decompressor: fewer context switches (ignored on files / if refused) */
#endif
  static char ibuf[1<<20], obuf[1<<22];
  setvbuf(stdin,ibuf,_IOFBF,sizeof ibuf); setvbuf(stdout,obuf,_IOFBF,sizeof obuf);
  char *l[4]={0}; size_t cap[4]={0}; ssize_t len[4];
  unsigned long long n=0,b=0;
  for(;;){
    len[0]=getline(&l[0],&cap[0],stdin);
    if(len[0]<0) break;
    for(int k=1;k<4;k++){len[k]=getline(&l[k],&cap[k],stdin); if(len[k]<0){fprintf(stderr,"truncated record\n");return 3;}}
    /* Python splits the blob on \n only; a line keeps a trailing \r etc. */
    for(int k=0;k<4;k++) if(len[k]>0&&l[k][len[k]-1]=='\n') len[k]--;
    char *h=l[0],*s=l[1],*pl=l[2],*q=l[3]; size_t hn=len[0],sn=len[1],qn=len[3];
    if(hn<1||h[0]!='@'||len[2]<1||pl[0]!='+'){fprintf(stderr,"irregular fastq\n");return 3;}
    strip(&s,&sn); strip(&q,&qn);
    if(sn!=qn){fprintf(stderr,"irregular fastq (len)\n");return 3;}
    /* name/desc as bytes h[1:].split(None,1) */
    char *p=h+1; size_t r=hn-1;
    while(r&&isbws((unsigned char)*p)){p++;r--;}
    char *nm=p; size_t nn=0; while(nn<r&&!isbws((unsigned char)nm[nn]))nn++;
    char *d=nm+nn; size_t dn=r-nn; while(dn&&isbws((unsigned char)*d)){d++;dn--;}
    if(frac<1.0){ uint64_t u=b2b8((const uint8_t*)pre,np,(const uint8_t*)nm,nn);
      if((double)u/18446744073709551616.0>=frac) continue; }
    n++; b+=sn;
    fputc('@',stdout); fwrite(nm,1,nn,stdout); if(dn){fputc(' ',stdout);fwrite(d,1,dn,stdout);}
    fputc('\n',stdout); fwrite(s,1,sn,stdout); fputs("\n+\n",stdout); fwrite(q,1,qn,stdout); fputc('\n',stdout);
  }
  if(fflush(stdout)!=0){perror("write");return 1;}
  FILE *st= argc>3? fopen(argv[3],"w"): stderr; if(!st){perror("stats");return 1;}
  fprintf(st,"%llu\t%llu\n",n,b); if(st!=stderr)fclose(st);
  return 0;
}
