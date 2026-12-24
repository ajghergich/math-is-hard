/* indep2.c -- independent check of the search for small matrices for Angell's AC.
 * Written from scratch by a separate reviewer; shares no code with acsearch.c.
 * Writes a certificate for EVERY rejected matrix (one per class up to renaming).
 *
 * 1. NC is parsed from Zach's MUltlog appendix tables (string transcription).
 * 2. Meet-semilattices with n<=8 are generated as naturally labelled posets
 *    built from ANTICHAINS of lower covers, and reduced to iso classes by an
 *    explicit canonical form (lexicographic minimum over all linear extensions).
 * 3. For each class, every involution is tried; DMBL axioms are checked in full
 *    (both distributive laws, De Morgan, involution); involutions are reduced
 *    modulo Aut(semilattice) by canonical conjugate.
 * 4. Test: for every candidate matrix (A,D) the 2-variable consequence relation
 *    of (A,D) is compared EXACTLY with that of NC, in both directions
 *    (completeness and soundness), multi-premise (M) and single-premise (S).
 *    No FDE, no AC2, no epimorphism, no free-algebra term list from NC alone:
 *    the joint subalgebra of A^(n^2) x NC^81 is generated directly.
 *    Failures emit explicit formula certificates (premises minimised greedily).
 *
 * usage: indep2 NMIN NMAX certfile [Smax]    e.g.  ./indep2 1 8 certs.txt
 *   Smax: largest n for which the single-premise up-set test is run (default 8)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 11
typedef unsigned __int128 u128;

/* ------------------------------------------------------------------ NC */
static const char *ncl[9] = {"ff","fu","ft","uf","uu","ut","tf","tu","tt"};
static const char *nc_and_s[9] = {
 "ff fu ft uf uu ut ff fu ft",
 "fu fu fu uu uu uu fu fu fu",
 "ft fu ft ut uu ut ft fu ft",
 "uf uu ut uf uu ut uf uu ut",
 "uu uu uu uu uu uu uu uu uu",
 "ut uu ut ut uu ut ut uu ut",
 "ff fu ft uf uu ut tf tu tt",
 "fu fu fu uu uu uu tu tu tu",
 "ft fu ft ut uu ut tt tu tt"};
static const char *nc_or_s[9] = {
 "ff fu ff uf uu uf tf tu tf",
 "fu fu fu uu uu uu tu tu tu",
 "ff fu ft uf uu ut tf tu tt",
 "uf uu uf uf uu uf uf uu uf",
 "uu uu uu uu uu uu uu uu uu",
 "uf uu ut uf uu ut uf uu ut",
 "tf tu tf uf uu uf tf tu tf",
 "tu tu tu uu uu uu tu tu tu",
 "tf tu tt uf uu ut tf tu tt"};
static const char *nc_neg_s[9] = {"ff","uf","tf","fu","uu","tu","ft","ut","tt"};
static int NCa[9][9], NCo[9][9], NCn[9], NCd[9];
/* FDE (twist of 2, idx 2t+f: T=2 F=1 B=3 N=0, designated t=1) and AC2 (t=0 b=1 n=2 f=3, designated n,f) */
static int Fm_[4][4],Fj_[4][4],Fn_[4]; static const int Am_[4][4]={{0,1,0,1},{1,1,1,1},{0,1,2,3},{1,1,3,3}}; static const int An_[4]={3,1,2,0};
static void init_fa(void){ for(int x=0;x<4;x++){ Fn_[x]=((x&1)<<1)|(x>>1); for(int y=0;y<4;y++){ Fm_[x][y]=(((x>>1)&(y>>1))<<1)|((x|y)&1); Fj_[x][y]=(((x>>1)|(y>>1))<<1)|((x&y)&1);} } }
static int fdes(int x){ return (x>>1)&1; } static int ades(int x){ return x==2||x==3; }
static int l2i(const char *s){ for(int i=0;i<9;i++) if(s[0]==ncl[i][0]&&s[1]==ncl[i][1]) return i; fprintf(stderr,"bad label\n"); exit(1); }
static void init_nc(void){
  for(int r=0;r<9;r++){ for(int c=0;c<9;c++){ NCa[r][c]=l2i(nc_and_s[r]+3*c); NCo[r][c]=l2i(nc_or_s[r]+3*c); } }
  for(int i=0;i<9;i++){ NCn[i]=l2i(nc_neg_s[i]); NCd[i]=(ncl[i][0]=='t'); }
  /* sanity: commutativity, De Morgan, involution */
  for(int x=0;x<9;x++){ if(NCn[NCn[x]]!=x){fprintf(stderr,"NC neg\n");exit(1);}
    for(int y=0;y<9;y++){ if(NCa[x][y]!=NCa[y][x]||NCo[x][y]!=NCo[y][x]){fprintf(stderr,"NC comm\n");exit(1);}
      if(NCn[NCa[x][y]]!=NCo[NCn[x]][NCn[y]]){fprintf(stderr,"NC demorgan\n");exit(1);} } }
}

/* ------------------------------------------------------------------ algebra */
static int n;
static uint32_t dn[MAXN];            /* dn[x] = set of elements <= x */
static int mt[MAXN][MAXN], jn[MAXN][MAXN], ng[MAXN];

static int meet_upto(int a,int b,int lim){ uint32_t L=dn[a]&dn[b]; for(int c=0;c<lim;c++) if(((L>>c)&1)&&dn[c]==L) return c; return -1; }

/* canonical codes of semilattices */
#define MAXSEMI 2000
static uint32_t semi_code[MAXSEMI][MAXN]; static int nsemi;
static uint32_t best[MAXN], cur[MAXN]; static int have_best, nl[MAXN];
static int pcmp(int j){ for(int i=0;i<=j;i++){ if(cur[i]<best[i]) return -1; if(cur[i]>best[i]) return 1; } return 0; }
static void canon_rec(int j,uint32_t asg){
  if(j==n){ if(!have_best||pcmp(n-1)<0){ memcpy(best,cur,sizeof best); have_best=1; } return; }
  for(int x=0;x<n;x++){
    if((asg>>x)&1) continue;
    if((dn[x]&~(1u<<x))&~asg) continue;
    nl[x]=j; uint32_t code=0;
    for(int y=0;y<n;y++) if((dn[x]>>y)&1) code|=1u<<nl[y];
    cur[j]=code;
    if(have_best&&pcmp(j)>0) continue;
    canon_rec(j+1,asg|(1u<<x));
  }
}
static long long n_labelled_semi;
static void store_semi(void){
  n_labelled_semi++;
  have_best=0; canon_rec(0,0);
  for(int s=0;s<nsemi;s++) if(!memcmp(semi_code[s],best,sizeof(uint32_t)*n)) return;
  if(nsemi>=MAXSEMI){fprintf(stderr,"MAXSEMI\n");exit(1);}
  memcpy(semi_code[nsemi++],best,sizeof(uint32_t)*n);
}
static void add_elem(int j){
  if(j==n){ store_semi(); return; }
  for(uint32_t A=1;A<(1u<<j);A++){
    int ok=1;
    for(int a=0;a<j&&ok;a++) if((A>>a)&1) if((dn[a]&~(1u<<a))&A) ok=0;
    if(!ok) continue;
    uint32_t D=1u<<j; for(int a=0;a<j;a++) if((A>>a)&1) D|=dn[a];
    dn[j]=D;
    int good=1; for(int a=0;a<j&&good;a++) if(meet_upto(a,j,j+1)<0) good=0;
    if(good) add_elem(j+1);
  }
}

/* automorphisms of the poset */
static int naut; static int aut[6000][MAXN];
static int ap[MAXN];
static void aut_rec(int x,uint32_t used){
  if(x==n){ if(naut>=6000){fprintf(stderr,"aut\n");exit(1);} memcpy(aut[naut++],ap,sizeof ap); return; }
  for(int c=0;c<n;c++) if(!((used>>c)&1)){
    int ok=1;
    for(int y=0;y<x&&ok;y++){
      int r1=(dn[x]>>y)&1, r2=(dn[c]>>ap[y])&1; if(r1!=r2) ok=0;
      r1=(dn[y]>>x)&1; r2=(dn[ap[y]]>>c)&1; if(r1!=r2) ok=0;
    }
    if(!ok) continue;
    ap[x]=c; aut_rec(x+1,used|(1u<<c));
  }
}

/* involutions */
static int ninv; static int invs[1000][MAXN]; static int iv[MAXN];
static void inv_rec(uint32_t rest){
  if(!rest){ memcpy(invs[ninv++],iv,sizeof iv); return; }
  int i=__builtin_ctz(rest);
  iv[i]=i; inv_rec(rest&~(1u<<i));
  for(int j=i+1;j<n;j++) if((rest>>j)&1){ iv[i]=j; iv[j]=i; inv_rec(rest&~(1u<<i)&~(1u<<j)); }
}

static int full_dmbl_check(void){
  for(int x=0;x<n;x++){
    if(ng[ng[x]]!=x) return 0;
    if(mt[x][x]!=x||jn[x][x]!=x) return 0;
    for(int y=0;y<n;y++){
      if(mt[x][y]!=mt[y][x]||jn[x][y]!=jn[y][x]) return 0;
      if(ng[mt[x][y]]!=jn[ng[x]][ng[y]]) return 0;
      if(ng[jn[x][y]]!=mt[ng[x]][ng[y]]) return 0;
      for(int z=0;z<n;z++){
        if(mt[x][mt[y][z]]!=mt[mt[x][y]][z]) return 0;
        if(jn[x][jn[y][z]]!=jn[jn[x][y]][z]) return 0;
        if(mt[x][jn[y][z]]!=jn[mt[x][y]][mt[x][z]]) return 0;
        if(jn[x][mt[y][z]]!=mt[jn[x][y]][jn[x][z]]) return 0;
      }
    }
  }
  return 1;
}

/* ------------------------------------------------------------------ joint free algebra */
#define MAXJ 60000
#define HCAP (1<<17)
static int LEN;                       /* n*n + 81 + 2 */
static unsigned char *jv;             /* MAXJ * LEN */
static int jop[MAXJ], ja[MAXJ], jb[MAXJ], NJ;
static int htab[HCAP];
static uint64_t hsh(const unsigned char *v){ uint64_t h=1469598103934665603ULL; for(int i=0;i<LEN;i++){ h^=v[i]; h*=1099511628211ULL; } return h; }
static int jadd(const unsigned char *v,int op,int a,int b){
  uint64_t h=hsh(v)&(HCAP-1);
  while(htab[h]>=0){ if(!memcmp(jv+(size_t)htab[h]*LEN,v,LEN)) return 0; h=(h+1)&(HCAP-1); }
  if(NJ>=MAXJ){ fprintf(stderr,"MAXJ exceeded\n"); exit(2); }
  memcpy(jv+(size_t)NJ*LEN,v,LEN); jop[NJ]=op; ja[NJ]=a; jb[NJ]=b; htab[h]=NJ; NJ++; return 1;
}
static void build_joint(void){
  int N2=n*n; LEN=N2+81+2; NJ=0; for(int i=0;i<HCAP;i++) htab[i]=-1;
  unsigned char v[MAXN*MAXN+83];
  for(int w=0;w<N2;w++) v[w]=w/n; for(int u=0;u<81;u++) v[N2+u]=u/9; v[N2+81]=3; v[N2+82]=2; jadd(v,0,0,0);
  for(int w=0;w<N2;w++) v[w]=w%n; for(int u=0;u<81;u++) v[N2+u]=u%9; v[N2+81]=0; v[N2+82]=0; jadd(v,1,0,0);
  for(int i=0;i<NJ;i++){
    unsigned char *x=jv+(size_t)i*LEN;
    for(int w=0;w<N2;w++) v[w]=ng[x[w]]; for(int u=0;u<81;u++) v[N2+u]=NCn[x[N2+u]]; v[N2+81]=Fn_[x[N2+81]]; v[N2+82]=An_[x[N2+82]]; jadd(v,2,i,0);
    for(int k=0;k<=i;k++){
      unsigned char *y=jv+(size_t)k*LEN; x=jv+(size_t)i*LEN;
      for(int w=0;w<N2;w++) v[w]=mt[x[w]][y[w]]; for(int u=0;u<81;u++) v[N2+u]=NCa[x[N2+u]][y[N2+u]]; v[N2+81]=Fm_[x[N2+81]][y[N2+81]]; v[N2+82]=Am_[x[N2+82]][y[N2+82]]; jadd(v,3,i,k);
      x=jv+(size_t)i*LEN; y=jv+(size_t)k*LEN;
      for(int w=0;w<N2;w++) v[w]=jn[x[w]][y[w]]; for(int u=0;u<81;u++) v[N2+u]=NCo[x[N2+u]][y[N2+u]]; v[N2+81]=Fj_[x[N2+81]][y[N2+81]]; v[N2+82]=Am_[x[N2+82]][y[N2+82]]; jadd(v,4,i,k);
    }
  }
}
static u128 mN[MAXJ], mA[MAXJ];

/* term printing */
static void pterm(FILE *f,int k){
  switch(jop[k]){ case 0: fputc('p',f); break; case 1: fputc('q',f); break;
    case 2: fputs("~",f); pterm(f,ja[k]); break;
    case 3: fputc('(',f); pterm(f,ja[k]); fputs(" & ",f); pterm(f,jb[k]); fputc(')',f); break;
    default: fputc('(',f); pterm(f,ja[k]); fputs(" | ",f); pterm(f,jb[k]); fputc(')',f); }
}

/* designation masks: bit i over valuations */
static u128 fullA, fullN;
static void set_masks(uint32_t D){
  int N2=n*n;
  for(int k=0;k<NJ;k++){ unsigned char *x=jv+(size_t)k*LEN; u128 m=0; for(int w=0;w<N2;w++) if((D>>x[w])&1) m|=((u128)1)<<w; mA[k]=m; }
}
static void set_maskN(void){
  int N2=n*n;
  for(int k=0;k<NJ;k++){ unsigned char *x=jv+(size_t)k*LEN; u128 m=0; for(int u=0;u<81;u++) if(NCd[x[N2+u]]) m|=((u128)1)<<u; mN[k]=m; }
}

/* (M) exact 2-variable comparison. returns 0 pass, 1 completeness fail, 2 soundness fail;
   fills witness valuation and conclusion index */
static int wit_val, wit_phi;
static int test_multi(void){
  int N2=n*n;
  for(int u=0;u<81;u++){
    u128 G=fullA;
    for(int k=0;k<NJ;k++) if((mN[k]>>u)&1) G&=mA[k];
    for(int k=0;k<NJ;k++) if(!((mN[k]>>u)&1) && !(G&~mA[k])){ wit_val=u; wit_phi=k; return 1; }
  }
  for(int w=0;w<N2;w++){
    u128 G=fullN;
    for(int k=0;k<NJ;k++) if((mA[k]>>w)&1) G&=mN[k];
    for(int k=0;k<NJ;k++) if(!((mA[k]>>w)&1) && !(G&~mN[k])){ wit_val=w; wit_phi=k; return 2; }
  }
  return 0;
}
/* (S) exact 2-variable comparison: returns 0 pass, 1 (A-valid, NC-invalid), 2 (NC-valid, A-invalid) */
static int wit_c, wit_d;
static int test_single(void){
  for(int c=0;c<NJ;c++) for(int d=0;d<NJ;d++){
    int ia=!(mA[c]&~mA[d]), in=!(mN[c]&~mN[d]);
    if(ia!=in){ wit_c=c; wit_d=d; return ia?1:2; }
  }
  return 0;
}

static FILE *cert; static long long ncert_written;
static void print_alg(FILE *f,uint32_t D){
  fprintf(f,"n=%d neg=",n); for(int x=0;x<n;x++) fprintf(f,"%d%s",ng[x],x<n-1?",":"");
  fprintf(f," D="); int first=1; for(int x=0;x<n;x++) if((D>>x)&1){ fprintf(f,"%s%d",first?"":",",x); first=0; }
  fprintf(f," meet="); for(int x=0;x<n;x++){ for(int y=0;y<n;y++) fprintf(f,"%d",mt[x][y]); if(x<n-1) fputc('/',f); }
  fputc('\n',f);
}
/* greedy minimisation of premise set for a multi certificate */
static void write_multi_cert(uint32_t D,int type){
  static int prem[MAXJ]; int np=0; int N2=n*n;
  if(type==1){ for(int k=0;k<NJ;k++) if((mN[k]>>wit_val)&1) prem[np++]=k; }
  else { for(int k=0;k<NJ;k++) if((mA[k]>>wit_val)&1) prem[np++]=k; }
  /* keep: premises entail phi in the 'valid' matrix (A for type1, NC for type2) */
  for(int i=0;i<np;){
    u128 G=(type==1)?fullA:fullN;
    for(int j=0;j<np;j++) if(j!=i) G&=(type==1)?mA[prem[j]]:mN[prem[j]];
    int still = (type==1)? !(G&~mA[wit_phi]) : !(G&~mN[wit_phi]);
    if(still){ prem[i]=prem[--np]; } else i++;
  }
  (void)N2;
  fprintf(cert,"CERT M%d ",type); print_alg(cert,D);
  fprintf(cert,"  premises %d\n",np);
  for(int i=0;i<np;i++){ fputs("  G ",cert); pterm(cert,prem[i]); fputc('\n',cert); }
  fputs("  C ",cert); pterm(cert,wit_phi); fputc('\n',cert);
  ncert_written++;
}
static void write_single_cert(uint32_t D,int type){
  fprintf(cert,"CERT S%d ",type); print_alg(cert,D);
  fputs("  A ",cert); pterm(cert,wit_c); fputc('\n',cert);
  fputs("  B ",cert); pterm(cert,wit_d); fputc('\n',cert);
  ncert_written++;
}


/* ------------------------------------------------------------------ controls */
static void load_tables(int nn,int M_[][MAXN],int Ng[],int J_[][MAXN]){
  n=nn; for(int x=0;x<n;x++){ ng[x]=Ng[x]; for(int y=0;y<n;y++){ mt[x][y]=M_[x][y]; jn[x][y]=J_[x][y]; } }
}
static void run_ctl(const char *name,uint32_t D){
  int ok=full_dmbl_check();
  build_joint(); set_maskN(); int N2=n*n; fullA=((((u128)1)<<N2)-1); set_masks(D);
  int rm=test_multi(); int wv=wit_val, wp=wit_phi;
  int rs=test_single();
  printf("CONTROL %-10s n=%d DMBL=%d |joint F2|=%d  (M)=%s  (S)=%s\n",name,n,ok,NJ,
    rm==0?"pass":(rm==1?"FAIL-completeness":"FAIL-soundness"), rs==0?"pass":(rs==1?"FAIL(A-valid,NC-invalid)":"FAIL(NC-valid,A-invalid)"));
  if(rm){ printf("   M-witness: valuation %d, conclusion ",wv); pterm(stdout,wp); printf("\n"); }
  if(rs){ printf("   S-witness: "); pterm(stdout,wit_c); printf("  vs  "); pterm(stdout,wit_d); printf("\n"); }
}
static void controls(void){
  static int M_[MAXN][MAXN], J_[MAXN][MAXN], Ng[MAXN];
  /* NC */
  for(int x=0;x<9;x++){ Ng[x]=NCn[x]; for(int y=0;y<9;y++){ M_[x][y]=NCa[x][y]; J_[x][y]=NCo[x][y]; } }
  uint32_t D=0; for(int x=0;x<9;x++) if(NCd[x]) D|=1u<<x;
  load_tables(9,M_,Ng,J_); run_ctl("NC",D);
  /* FDE as twist of 2: index 2*t+f ; T=2 F=1 B=3 N=0 */
  int fm[4][4],fj[4][4],fn[4];
  for(int x=0;x<4;x++){ fn[x]=((x&1)<<1)|(x>>1); for(int y=0;y<4;y++){ fm[x][y]=(((x>>1)&(y>>1))<<1)|((x|y)&1); fj[x][y]=(((x>>1)|(y>>1))<<1)|((x&y)&1); } }
  /* AC2 from Zach's spec: t=0 b=1 n=2 f=3 */
  int am[4][4]={{0,1,0,1},{1,1,1,1},{0,1,2,3},{1,1,3,3}}; int an[4]={3,1,2,0};
  for(int x=0;x<4;x++){ Ng[x]=fn[x]; for(int y=0;y<4;y++){ M_[x][y]=fm[x][y]; J_[x][y]=fj[x][y]; } }
  load_tables(4,M_,Ng,J_); run_ctl("FDE",(1u<<2)|(1u<<3));
  for(int x=0;x<4;x++){ Ng[x]=an[x]; for(int y=0;y<4;y++){ M_[x][y]=am[x][y]; J_[x][y]=am[x][y]; } }
  load_tables(4,M_,Ng,J_); run_ctl("AC2",(1u<<2)|(1u<<3));
  /* N7 = subalgebra {(x,b)} u {(N,y)} of FDE x AC2, D = {Bb,Tb,Nn,Nf} */
  int px[16],py[16],k=0, id[4][4];
  for(int x=0;x<4;x++) for(int y=0;y<4;y++) id[x][y]=-1;
  for(int x=0;x<4;x++) for(int y=0;y<4;y++) if(y==1||x==0){ px[k]=x; py[k]=y; id[x][y]=k; k++; }
  for(int a=0;a<k;a++){ Ng[a]=id[fn[px[a]]][an[py[a]]]; for(int b=0;b<k;b++){
      M_[a][b]=id[fm[px[a]][px[b]]][am[py[a]][py[b]]]; J_[a][b]=id[fj[px[a]][px[b]]][am[py[a]][py[b]]];
      if(M_[a][b]<0||J_[a][b]<0||Ng[a]<0){ printf("N7 not closed!\n"); return; } } }
  D=0; for(int a=0;a<k;a++){ int fdes=(px[a]>>1)&1, ades=(py[a]==2||py[a]==3); if(fdes||ades) D|=1u<<a; }
  load_tables(k,M_,Ng,J_); run_ctl("N7",D);
  printf("   N7 elements:"); for(int a=0;a<k;a++) printf(" %c%c%s","NFTB"[px[a]],"tbnf"[py[a]],((D>>a)&1)?"*":""); printf("\n");
  /* NC minus ff, NC minus tt */
  for(int drop=0; drop<2; drop++){
    int del = drop==0? 0 : 8; int map[9], inv[9], m=0;
    for(int x=0;x<9;x++) if(x!=del){ map[x]=m; inv[m]=x; m++; }
    int closed=1;
    for(int a=0;a<m;a++){ int na=NCn[inv[a]]; if(na==del) closed=0; else Ng[a]=map[na];
      for(int b=0;b<m;b++){ int c1=NCa[inv[a]][inv[b]], c2=NCo[inv[a]][inv[b]]; if(c1==del||c2==del) closed=0; else { M_[a][b]=map[c1]; J_[a][b]=map[c2]; } } }
    if(!closed){ printf("NC minus %s not closed\n", ncl[del]); continue; }
    D=0; for(int a=0;a<m;a++) if(NCd[inv[a]]) D|=1u<<a;
    load_tables(m,M_,Ng,J_); run_ctl(drop==0?"NC-ff":"NC-tt",D);
  }
}


static int leib_reduced(uint32_t D){
  static unsigned char R[MAXN][MAXN];
  for(int a=0;a<n;a++) for(int b=0;b<n;b++) R[a][b]=(((D>>a)&1)==((D>>b)&1));
  int ch=1;
  while(ch){ ch=0;
    for(int a=0;a<n;a++) for(int b=0;b<n;b++) if(R[a][b]){
      int bad=!R[ng[a]][ng[b]];
      for(int c=0;c<n&&!bad;c++) if(!R[mt[a][c]][mt[b][c]]||!R[jn[a][c]][jn[b][c]]) bad=1;
      if(bad){ R[a][b]=0; ch=1; } }
  }
  for(int a=0;a<n;a++) for(int b=0;b<n;b++) if(a!=b&&R[a][b]) return 0;
  return 1;
}
/* which=0 FDE, 1 AC2 ; returns multi_ok, single_ok via pointers */
static void fa_tests(int which,int *mok,int *sok){
  int N2=n*n; int off=N2+81+which;
  u128 G=fullA;
  for(int k=0;k<NJ;k++){ int d= which==0? fdes(jv[(size_t)k*LEN+off]) : ades(jv[(size_t)k*LEN+off]); if(d) G&=mA[k]; }
  int ok=1; for(int k=0;k<NJ&&ok;k++){ int d= which==0? fdes(jv[(size_t)k*LEN+off]) : ades(jv[(size_t)k*LEN+off]); if(!d && !(G&~mA[k])) ok=0; }
  *mok=ok; ok=1;
  for(int c=0;c<NJ&&ok;c++){ int dc= which==0? fdes(jv[(size_t)c*LEN+off]) : ades(jv[(size_t)c*LEN+off]); if(!dc) continue;
    for(int d=0;d<NJ;d++){ int dd= which==0? fdes(jv[(size_t)d*LEN+off]) : ades(jv[(size_t)d*LEN+off]); if(dd) continue;
      if(!(mA[c]&~mA[d])){ ok=0; break; } } }
  *sok=ok;
}
static long long t_mred, t_mf, t_ma, t_mb, t_sred, t_sf, t_sa, t_sb, t_sexact_red;

/* ------------------------------------------------------------------ driver */
static long long cnt_alg, cnt_filtcls, cnt_upcls, cnt_Mpass, cnt_Spass, cnt_Mfail[3], cnt_Sfail[3];
static long long cnt_filt_lab, cnt_up_lab; static int maxNJ, minNJ; static long long n_not266;
static int Smax=8;
static int cur_aautn; static int aaut[6000][MAXN];

static void process_dmbl(void){
  cnt_alg++;
  /* automorphisms of the algebra = poset automorphisms commuting with neg */
  cur_aautn=0;
  for(int t=0;t<naut;t++){ int ok=1; for(int x=0;x<n;x++) if(aut[t][ng[x]]!=ng[aut[t][x]]){ok=0;break;} if(ok) memcpy(aaut[cur_aautn++],aut[t],sizeof aut[t]); }
  build_joint(); set_maskN();
  if(NJ>maxNJ) maxNJ=NJ; if(NJ<minNJ) minNJ=NJ; if(NJ!=266) n_not266++;
  int N2=n*n; fullA=(N2==128)?~(u128)0:((((u128)1)<<N2)-1);
  for(uint32_t D=1; D+1<(1u<<n); D++){
    int up=1;
    for(int x=0;x<n&&up;x++) if((D>>x)&1) for(int y=0;y<n;y++) if(((dn[y]>>x)&1)&&!((D>>y)&1)){up=0;break;}
    if(!up) continue;
    int filt=1; for(int x=0;x<n&&filt;x++) if((D>>x)&1) for(int y=0;y<n;y++) if(((D>>y)&1)&&!((D>>mt[x][y])&1)){filt=0;break;}
    /* canonical under algebra automorphisms: count only orbit minima */
    int minimal=1;
    for(int t=0;t<cur_aautn&&minimal;t++){ uint32_t E=0; for(int x=0;x<n;x++) if((D>>x)&1) E|=1u<<aaut[t][x]; if(E<D) minimal=0; }
    if(!filt && n>Smax) continue;
    set_masks(D);
    if(minimal){ int red=leib_reduced(D); if(red){ int mf,sf,ma,sa; fa_tests(0,&mf,&sf); fa_tests(1,&ma,&sa);
        if(filt){ t_mred++; t_mf+=mf; t_ma+=ma; t_mb+=(mf&&ma); }
        if(n<=Smax){ t_sred++; t_sf+=sf; t_sa+=sa; t_sb+=(sf&&sa); if(test_single()==0) t_sexact_red++; } } }
    if(filt){ cnt_filt_lab++; if(minimal) cnt_filtcls++;
      int r=test_multi(); cnt_Mfail[r]+= minimal;
      if(r==0){ if(minimal) cnt_Mpass++; fprintf(stdout,"PASS-M "); print_alg(stdout,D); }
      else if(minimal && cert) write_multi_cert(D,r);
    }
    if(n<=Smax){ cnt_up_lab++; if(minimal) cnt_upcls++;
      int r=test_single(); cnt_Sfail[r]+=minimal;
      if(r==0){ if(minimal) cnt_Spass++; fprintf(stdout,"PASS-S "); print_alg(stdout,D); }
      else if(minimal && cert) write_single_cert(D,r);
    }
  }
}

static void process_semi_class(int s){
  for(int j=0;j<n;j++) dn[j]=semi_code[s][j];
  for(int a=0;a<n;a++) for(int b=0;b<n;b++){ int m=meet_upto(a,b,n); if(m<0){fprintf(stderr,"canon not semilattice\n");exit(1);} mt[a][b]=m; }
  naut=0; aut_rec(0,0);
  /* involution classes modulo Aut(poset) */
  static int reps[1000][MAXN]; int nrep=0;
  for(int t=0;t<ninv;t++){
    for(int x=0;x<n;x++) ng[x]=invs[t][x];
    for(int x=0;x<n;x++) for(int y=0;y<n;y++) jn[x][y]=ng[mt[ng[x]][ng[y]]];
    if(!full_dmbl_check()) continue;
    int bestc[MAXN]; int hb=0;
    for(int g=0;g<naut;g++){
      int h[MAXN]; for(int x=0;x<n;x++) h[aut[g][x]]=aut[g][ng[x]];
      if(!hb||memcmp(h,bestc,sizeof(int)*n)<0){ memcpy(bestc,h,sizeof(int)*n); hb=1; }
    }
    int dup=0; for(int r=0;r<nrep;r++) if(!memcmp(reps[r],bestc,sizeof(int)*n)){dup=1;break;}
    if(dup) continue;
    memcpy(reps[nrep++],bestc,sizeof(int)*n);
  }
  for(int r=0;r<nrep;r++){
    for(int x=0;x<n;x++) ng[x]=reps[r][x];
    for(int x=0;x<n;x++) for(int y=0;y<n;y++) jn[x][y]=ng[mt[ng[x]][ng[y]]];
    if(!full_dmbl_check()){fprintf(stderr,"rep not dmbl\n");exit(1);}
    process_dmbl();
  }
}

int main(int argc,char **argv){
  if(argc>1 && !strcmp(argv[1],"ctl")){ init_nc(); fullN=(((u128)1)<<81)-1; init_fa(); jv=malloc((size_t)MAXJ*(MAXN*MAXN+83)); controls(); return 0; }
  int nmin=atoi(argv[1]), nmax=atoi(argv[2]);
  if(argc>3) cert=fopen(argv[3],"w");
  if(argc>4) Smax=atoi(argv[4]);
  init_nc(); init_fa();
  fullN=(((u128)1)<<81)-1;
  jv=malloc((size_t)MAXJ*(MAXN*MAXN+83));
  for(n=nmin;n<=nmax;n++){
    nsemi=0; n_labelled_semi=0; dn[0]=1;
    if(n==1) store_semi(); else add_elem(1);
    ninv=0; inv_rec((1u<<n)-1);
    cnt_alg=cnt_filtcls=cnt_upcls=cnt_Mpass=cnt_Spass=cnt_filt_lab=cnt_up_lab=0; n_not266=0;
    t_mred=t_mf=t_ma=t_mb=t_sred=t_sf=t_sa=t_sb=t_sexact_red=0;
    memset(cnt_Mfail,0,sizeof cnt_Mfail); memset(cnt_Sfail,0,sizeof cnt_Sfail); maxNJ=0; minNJ=1<<30;
    for(int s=0;s<nsemi;s++) process_semi_class(s);
    printf("n=%d labelled-semis=%lld semilattice-classes=%d involutions=%d DMBL-classes=%lld | filter-classes=%lld (M) pass=%lld failC=%lld failS=%lld | upset-classes=%lld (S) pass=%lld failC=%lld failS=%lld | joint |F2| min=%d max=%d (#!=266: %lld)\n",
      n,n_labelled_semi,nsemi,ninv,cnt_alg,cnt_filtcls,cnt_Mpass,cnt_Mfail[1],cnt_Mfail[2],cnt_upcls,cnt_Spass,cnt_Sfail[1],cnt_Sfail[2],minNJ,maxNJ,n_not266);
    printf("   TABLE n=%d (M) reduced=%lld FDEok=%lld AC2ok=%lld both=%lld | (S) reduced=%lld FDEok=%lld AC2ok=%lld both=%lld exact2var-pass(reduced)=%lld\n",n,t_mred,t_mf,t_ma,t_mb,t_sred,t_sf,t_sa,t_sb,t_sexact_red);
    fflush(stdout);
  }
  if(cert){ fclose(cert); fprintf(stderr,"certs written %lld\n",ncert_written); }
  return 0;
}
