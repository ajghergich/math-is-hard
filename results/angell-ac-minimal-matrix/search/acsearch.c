/* acsearch.c -- exhaustive search for small characteristic matrices of Log(NC)
 * (Angell's AC, Ferguson's 9-valued matrix NC, Zach LLP 32 (2023)).
 *
 * Candidates: reduced matrices <A, D> with |A| = n, where A is a De Morgan
 * bisemilattice (meet semilattice + involution, join := neg(meet(neg,neg)),
 * meet distributes over join).  This is exactly V(NC) (see the paper).
 *   multi reading : D = proper principal meet-filter (adjunction + simplification)
 *   single reading: D = nonempty proper up-set of the meet order (simplification)
 * Completeness tests (both 2-generated):
 *   FDE in Mod(Log N) and AC2 in Mod(Log N)            (multi)
 *   single-premise version of the same                 (single)
 * using the straight-line program of the 2-generated free algebra F(2),
 * computed inside NC^(9^2).  Counts are taken up to isomorphism by the
 * weight |Aut|/e(S) over naturally labelled copies (e = linear extensions).
 *
 * usage: acsearch NMIN NMAX      e.g.  ./acsearch 1 8 > search.txt     (survivors are printed too)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 9
#define MAXT 400
typedef unsigned char u8;

/* ---------- reference algebras ---------- */
static int wk_and(int a,int b){ if(a==1||b==1) return 1; return (a==2&&b==2)?2:0; }
static int wk_or (int a,int b){ if(a==1||b==1) return 1; return (a==2||b==2)?2:0; }
/* NC value v = 3*a+b, a,b in {0=f,1=u,2=t} */
static int nc_meet(int x,int y){ return 3*wk_and(x/3,y/3)+wk_or(x%3,y%3); }
static int nc_join(int x,int y){ return 3*wk_or(x/3,y/3)+wk_and(x%3,y%3); }
static int nc_neg(int x){ return 3*(x%3)+x/3; }
static int nc_des(int x){ return x/3==2; }
/* FDE as twist of B2: v = 2*t + f ; T=(1,0)=2 F=(0,1)=1 B=(1,1)=3 N=(0,0)=0 */
static int fde_meet(int x,int y){ return 2*((x>>1)&(y>>1)) | ((x&1)|(y&1)); }
static int fde_join(int x,int y){ return 2*((x>>1)|(y>>1)) | ((x&1)&(y&1)); }
static int fde_neg(int x){ return ((x&1)<<1)|(x>>1); }
static int fde_des(int x){ return x>>1; }
/* AC2 from Zach's MUltlog spec, order t=0,b=1,n=2,f=3 ; meet = join */
static const int ac2_tab[4][4]={{0,1,0,1},{1,1,1,1},{0,1,2,3},{1,1,3,3}};
static const int ac2_negt[4]={3,1,2,0};
static int ac2_des(int x){ return x==2||x==3; }

/* ---------- free algebra F(2) as straight-line program ---------- */
static int NT;                    /* number of terms */
static int top[MAXT], ta[MAXT], tb[MAXT]; /* op: 0=x 1=y 2=neg 3=meet 4=join */
static u8 fvec[MAXT][81];
static int mval_fde[MAXT], mval_ac2[MAXT];

static int find_vec(u8 *v){ for(int k=0;k<NT;k++) if(!memcmp(fvec[k],v,81)) return k; return -1; }
static int add_vec(u8 *v,int op,int a,int b){
  int k=find_vec(v); if(k>=0) return 0;
  if(NT>=MAXT){ fprintf(stderr,"MAXT\n"); exit(1); }
  memcpy(fvec[NT],v,81); top[NT]=op; ta[NT]=a; tb[NT]=b; NT++; return 1;
}
static void build_free2(void){
  u8 v[81]; NT=0;
  for(int i=0;i<81;i++) v[i]=i/9; add_vec(v,0,0,0);
  for(int i=0;i<81;i++) v[i]=i%9; add_vec(v,1,0,0);
  for(int done=0; done<NT; done++){
    int e=done;
    for(int i=0;i<81;i++) v[i]=nc_neg(fvec[e][i]); add_vec(v,2,e,0);
    for(int f=0; f<=e; f++){
      for(int i=0;i<81;i++) v[i]=nc_meet(fvec[e][i],fvec[f][i]); add_vec(v,3,e,f);
      for(int i=0;i<81;i++) v[i]=nc_join(fvec[e][i],fvec[f][i]); add_vec(v,4,e,f);
    }
    /* new elements appended after e are combined when their turn comes, with all f<=them */
  }
  /* evaluate in FDE (gens B=3, N=0) and AC2 (gens n=2, t=0) */
  for(int k=0;k<NT;k++){
    int a=ta[k], b=tb[k];
    switch(top[k]){
      case 0: mval_fde[k]=3; mval_ac2[k]=2; break;
      case 1: mval_fde[k]=0; mval_ac2[k]=0; break;
      case 2: mval_fde[k]=fde_neg(mval_fde[a]); mval_ac2[k]=ac2_negt[mval_ac2[a]]; break;
      case 3: mval_fde[k]=fde_meet(mval_fde[a],mval_fde[b]); mval_ac2[k]=ac2_tab[mval_ac2[a]][mval_ac2[b]]; break;
      case 4: mval_fde[k]=fde_join(mval_fde[a],mval_fde[b]); mval_ac2[k]=ac2_tab[mval_ac2[a]][mval_ac2[b]]; break;
    }
  }
}

/* ---------- current candidate algebra ---------- */
static int n;
static uint32_t le[MAXN];          /* le[j] = mask of elements <= j */
static u8 meet[MAXN][MAXN], join_[MAXN][MAXN], neg[MAXN];
static double esz;                 /* linear extensions */
static int ninv; static u8 invs[3000][MAXN];
static u8 tval[MAXT][MAXN*MAXN];
static int naut; static u8 aut[50000][MAXN];

/* statistics per n */
static double c_semi, c_alg, c_mf, c_mfred, c_mfde, c_mac2, c_mboth;
static double c_su, c_sured, c_sfde, c_sac2, c_sboth;
static double a_mboth, a_sboth; static FILE *rdump;
static long long l_semi, l_pairs, l_alg;
static FILE *dump;

static u8 ip[MAXN]; static int iused[MAXN];
static void inv_rec(int i){
  while(i<n && iused[i]) i++;
  if(i==n){ memcpy(invs[ninv++],ip,MAXN); return; }
  iused[i]=1; ip[i]=i; inv_rec(i+1);
  for(int j=i+1;j<n;j++) if(!iused[j]){ iused[j]=1; ip[i]=j; ip[j]=i; inv_rec(i+1); iused[j]=0; }
  iused[i]=0;
}
static void gen_invs(void){ ninv=0; memset(iused,0,sizeof iused); memset(ip,0,sizeof ip); inv_rec(0); }

static int perm_ok_partial(u8 *s,int x,int use_neg){
  /* check new assignment s[x] against s[0..x] */
  for(int y=0;y<=x;y++){
    int a=(le[x]>>y)&1, b=(le[s[x]]>>s[y])&1; if(a!=b) return 0;
    a=(le[y]>>x)&1; b=(le[s[y]]>>s[x])&1; if(a!=b) return 0;
  }
  if(use_neg){
    int nx=neg[x];
    if(nx<=x){ if(s[nx]!=neg[s[x]]) return 0; }
  }
  return 1;
}
static int autcount_only; static long long acount;
static void aut_rec(u8 *s,int x,int *usedm,int use_neg){
  if(x==n){ if(autcount_only){acount++;} else { if(naut<50000) memcpy(aut[naut],s,MAXN); naut++; } return; }
  for(int c=0;c<n;c++) if(!((*usedm>>c)&1)){
    s[x]=c; if(!perm_ok_partial(s,x,use_neg)) continue;
    *usedm|=1<<c; aut_rec(s,x+1,usedm,use_neg); *usedm&=~(1<<c);
  }
}

static int leibniz_reduced(uint32_t D){
  int cls[MAXN], nc2[MAXN]; int ncls;
  for(int x=0;x<n;x++) cls[x]=(D>>x)&1;
  for(;;){
    /* signature-based renumbering */
    ncls=0; int rep[MAXN];
    for(int x=0;x<n;x++){
      int found=-1;
      for(int r=0;r<ncls;r++){ int y=rep[r];
        if(cls[x]!=cls[y]||cls[neg[x]]!=cls[neg[y]]) continue;
        int ok=1; for(int c=0;c<n&&ok;c++){ if(cls[meet[x][c]]!=cls[meet[y][c]]||cls[join_[x][c]]!=cls[join_[y][c]]) ok=0; }
        if(ok){found=r;break;}
      }
      if(found<0){ rep[ncls]=x; found=ncls++; }
      nc2[x]=found;
    }
    int same=1; /* stable iff number of classes unchanged */
    int old=0; { int seen[MAXN*2]; memset(seen,0,sizeof seen); for(int x=0;x<n;x++) if(!seen[cls[x]]){seen[cls[x]]=1; old++;} }
    if(ncls!=old) same=0;
    memcpy(cls,nc2,sizeof cls);
    if(same) break;
  }
  return ncls==n;
}

static void print_matrix(FILE *f,uint32_t D,const char *tag){
  fprintf(f,"%s n=%d neg=",tag,n); for(int x=0;x<n;x++) fprintf(f,"%d",neg[x]);
  fprintf(f," D="); for(int x=0;x<n;x++) if((D>>x)&1) fprintf(f,"%d",x);
  fprintf(f," meet="); for(int x=0;x<n;x++){ for(int y=0;y<n;y++) fprintf(f,"%d",meet[x][y]); fprintf(f,x<n-1?"/":"");} fprintf(f,"\n");
}

static void process_algebra(void){
  /* automorphisms of (S, neg) */
  u8 s[MAXN]; int usedm=0; naut=0; autcount_only=0; aut_rec(s,0,&usedm,1);
  if(naut>50000){ fprintf(stderr,"too many auts\n"); exit(1); }
  c_alg += naut/esz; l_alg++;
  /* term values on all pairs */
  int N2=n*n;
  for(int k=0;k<NT;k++){
    int a=ta[k],b=tb[k];
    for(int i=0;i<N2;i++){
      u8 v;
      switch(top[k]){ case 0: v=i/n; break; case 1: v=i%n; break;
        case 2: v=neg[tval[a][i]]; break; case 3: v=meet[tval[a][i]][tval[b][i]]; break;
        default: v=join_[tval[a][i]][tval[b][i]]; }
      tval[k][i]=v;
    }
  }
  if(dump && 0) { fprintf(dump,"ALG n=%d naut=%d e=%.0f neg=",n,naut,esz); for(int x=0;x<n;x++) fprintf(dump,"%d",neg[x]);
    fprintf(dump," meet="); for(int x=0;x<n;x++){ for(int y=0;y<n;y++) fprintf(dump,"%d",meet[x][y]); fprintf(dump,x<n-1?"/":"");} fprintf(dump,"\n"); }
  /* up-sets of the meet order */
  for(uint32_t D=1; D+1 < (1u<<n); D++){
    int up=1; for(int x=0;x<n&&up;x++) if((D>>x)&1){ /* every y >= x must be in D */
      for(int y=0;y<n;y++) if(((le[y]>>x)&1) && !((D>>y)&1)){ up=0; break; } }
    if(!up) continue;
    /* principal filter? up-set closed under meet */
    int filt=1; for(int x=0;x<n&&filt;x++) if((D>>x)&1) for(int y=0;y<n;y++) if(((D>>y)&1) && !((D>>meet[x][y])&1)){ filt=0; break; }
    /* automorphisms preserving D */
    int ad=0; for(int t=0;t<naut;t++){ int ok=1; for(int x=0;x<n;x++) if(((D>>x)&1)!=((D>>aut[t][x])&1)){ok=0;break;} ad+=ok; }
    double w=ad/esz;
    c_su+=w; if(filt) c_mf+=w;
    int red=leibniz_reduced(D);
    if(red){ c_sured+=w; if(filt) c_mfred+=w; }
    uint64_t mask[MAXT];
    for(int k=0;k<NT;k++){ uint64_t m=0; for(int i=0;i<N2;i++) if((D>>tval[k][i])&1) m|=1ULL<<i; mask[k]=m; }
    int okm[2], oks[2];
    for(int which=0; which<2; which++){
      int *mv = which==0? mval_fde : mval_ac2;
      uint64_t G=~0ULL; if(N2<64) G=(1ULL<<N2)-1;
      for(int k=0;k<NT;k++){ int des = which==0? fde_des(mv[k]) : ac2_des(mv[k]); if(des) G&=mask[k]; }
      int ok=1; for(int k=0;k<NT&&ok;k++){ int des = which==0? fde_des(mv[k]) : ac2_des(mv[k]); if(!des && !(G & ~mask[k])) ok=0; }
      okm[which]=ok;
      ok=1;
      for(int k1=0;k1<NT&&ok;k1++){ int d1 = which==0? fde_des(mv[k1]) : ac2_des(mv[k1]); if(!d1) continue;
        for(int k2=0;k2<NT;k2++){ int d2 = which==0? fde_des(mv[k2]) : ac2_des(mv[k2]); if(d2) continue;
          if(!(mask[k1] & ~mask[k2])){ ok=0; break; } } }
      oks[which]=ok;
    }
    if(oks[0]&&oks[1]) a_sboth+=w;
    if(filt && okm[0]&&okm[1]) a_mboth+=w;
    if(rdump && red){ char tag[64]; sprintf(tag,"RED filt=%d m=%d%d s=%d%d",filt,okm[0],okm[1],oks[0],oks[1]); print_matrix(rdump,D,tag); }
    if(!red) continue;
    if(oks[0]) c_sfde+=w; if(oks[1]) c_sac2+=w;
    if(oks[0]&&oks[1]){ c_sboth+=w; print_matrix(stdout,D,"SURVIVOR-single"); }
    if(filt){
      if(okm[0]) c_mfde+=w; if(okm[1]) c_mac2+=w;
      if(okm[0]&&okm[1]){ c_mboth+=w; print_matrix(stdout,D,"SURVIVOR-multi"); }
    }
    if(dump && 0) { fprintf(dump," D=%u filt=%d w=%d/%.0f m=%d%d s=%d%d\n",D,filt,ad,esz,okm[0],okm[1],oks[0],oks[1]); }
  }
}

static void process_semilattice(void){
  /* meet table */
  for(int a=0;a<n;a++) for(int b=0;b<n;b++){
    uint32_t L=le[a]&le[b]; int m=-1;
    for(int c=0;c<n;c++) if(((L>>c)&1) && le[c]==L){ m=c; break; }
    if(m<0) return;
    meet[a][b]=m;
  }
  l_semi++;
  /* linear extensions */
  static double f[1<<MAXN]; int full=(1<<n)-1;
  for(int U=0;U<=full;U++) f[U]=0; f[0]=1;
  for(int U=0;U<=full;U++) if(f[U]>0) for(int x=0;x<n;x++) if(!((U>>x)&1) && ((le[x]&~(1u<<x))&~U)==0) f[U|(1<<x)]+=f[U];
  esz=f[full];
  /* semilattice automorphisms (for the control count) */
  { u8 s[MAXN]; int usedm=0; autcount_only=1; acount=0; aut_rec(s,0,&usedm,0); c_semi += acount/esz; autcount_only=0; }
  for(int t=0;t<ninv;t++){
    memcpy(neg,invs[t],MAXN); l_pairs++;
    for(int x=0;x<n;x++) for(int y=0;y<n;y++) join_[x][y]=neg[meet[neg[x]][neg[y]]];
    int ok=1;
    for(int x=0;x<n&&ok;x++) for(int y=0;y<n&&ok;y++) for(int z=0;z<n;z++)
      if(meet[x][join_[y][z]]!=join_[meet[x][y]][meet[x][z]]){ ok=0; break; }
    if(ok) process_algebra();
  }
}

static void rec_poset(int j){
  if(j==n){ process_semilattice(); return; }
  if(j==0){ le[0]=1; rec_poset(1); return; }
  for(uint32_t m=0; m < (1u<<(j-1)); m++){
    uint32_t Dn = 1u | (m<<1);
    int closed=1; for(int a=0;a<j;a++) if(((Dn>>a)&1) && (le[a]&~Dn)){ closed=0; break; }
    if(!closed) continue;
    le[j]=Dn|(1u<<j); rec_poset(j+1);
  }
}

int main(int argc,char **argv){
  int nmin=atoi(argv[1]), nmax=atoi(argv[2]);
  if(argc>3) dump=fopen(argv[3],"w");
  if(argc>4) rdump=fopen(argv[4],"w");
  build_free2();
  int nd_fde=0,nd_ac2=0; for(int k=0;k<NT;k++){ nd_fde+=fde_des(mval_fde[k]); nd_ac2+=ac2_des(mval_ac2[k]); }
  printf("free algebra F(2) inside NC^81: %d elements (theory: 266); FDE-designated %d, AC2-designated %d\n",NT,nd_fde,nd_ac2);
  printf("n | semilattices | DMBL algebras | multi: filters reduced FDEok AC2ok both | single: upsets reduced FDEok AC2ok both | labelled: semis pairs algebras\n");
  for(n=nmin;n<=nmax;n++){
    c_semi=c_alg=c_mf=c_mfred=c_mfde=c_mac2=c_mboth=0; c_su=c_sured=c_sfde=c_sac2=c_sboth=0; a_mboth=a_sboth=0; l_semi=l_pairs=l_alg=0;
    gen_invs(); rec_poset(0);
    printf("%d | %.3f | %.3f | %.3f %.3f %.3f %.3f %.3f | %.3f %.3f %.3f %.3f %.3f | %lld %lld %lld (inv %d)\n",
      n,c_semi,c_alg,c_mf,c_mfred,c_mfde,c_mac2,c_mboth,c_su,c_sured,c_sfde,c_sac2,c_sboth,l_semi,l_pairs,l_alg,ninv);
    printf("   n=%d  pass-both over ALL (unreduced too) filter matrices: %.3f ; over ALL up-set matrices: %.3f\n",n,a_mboth,a_sboth);
    fflush(stdout);
  }
  if(dump) fclose(dump);
  return 0;
}
