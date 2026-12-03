#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using B=uint64_t;
using Clock=std::chrono::steady_clock;
constexpr int M=49,Q=4608;
B bit(int i){return B(1)<<i;}
int pop(B b){return __builtin_popcountll(b);}
struct Timeout{};struct Found{};
struct Job{
 int n,L,cap,lo,hi,shard=0;
 double maxsecs; B maxnodes,nodes=0,trials=0,all;
 Clock::time_point start=Clock::now();
 bool have[Q+1]{}; int xp[M],yp[M],byrow[M],sq[M]; B leg[Q+1]{}, mirror[Q+1]{};
 // For a pair of opposite corners, needed gap labels indexed 1..floor(L/2).
 // A norm supporting both roles for the SAME point pays twice for that label.
 B roles[Q+1]{}, equal[Q+1]{}, gap[Q+1]{};
 std::vector<B> groups,gapgroups;
 double elapsed(){return std::chrono::duration<double>(Clock::now()-start).count();}
 void poll(){if((maxsecs&&elapsed()>=maxsecs)||(maxnodes&&nodes>=maxnodes))throw Timeout{};}
 struct State{B unit=0,doubleunit=0,global=0,legs=0,back=0;int count=0;};
 Job(int n_,int cap_,int lo_,int hi_,double sec_,B lim):
 n(n_),L(n-1),cap(cap_),lo(lo_),hi(hi_),maxsecs(sec_),maxnodes(lim),all(bit(n)-1){
   for(int i=0;i<n;i++)sq[i]=i*i;
   std::fill_n(byrow,M,-1);
   for(int a=1;a<=L;a++)for(int b=1;b<=L;b++){
     int q=sq[a]+sq[b];leg[q]|=bit(a); mirror[q]|=bit(L-a);
     if(b<=std::max(n/2,a))gap[q]|=bit(a);
   }
   for(int x=1;x<=L/2;x++)for(int y=1;y<L;y++){
     int u=sq[x]+sq[y],v=sq[L-x]+sq[L-y];
     roles[u]|=bit(x);roles[v]|=bit(x);if(u==v)equal[u]|=bit(x);
   }
   groups=make_groups(roles,equal,L/2);
   B zero[Q+1]{};gapgroups=make_groups(gap,zero,L);
 }
 // Construct deterministic groups of labels with at most two units per norm.
 std::vector<B> make_groups(B* support,B* twice,int end){
   uint32_t rng=31415926;
   auto rnd=[&](){rng^=rng<<13;rng^=rng>>17;rng^=rng<<5;return rng;};
   std::vector<int> inc[M];for(int q=1;q<=2*sq[L];q++)for(int x=1;x<=end;x++)
     if(support[q]&bit(x))inc[x].push_back(q);
   std::vector<B> out;
   for(int rep=0;rep<160;rep++){
     std::vector<std::pair<double,int>> order;
     for(int x=1;x<=end;x++)if(!inc[x].empty())order.push_back({(1.0+(rnd()%2000)/400.0)*inc[x].size(),x});
     std::sort(order.begin(),order.end());unsigned char spent[Q+1]{};B g=0;
     for(auto z:order){
       int x=z.second,valid=1;for(int q:inc[x])if(spent[q]+1+!!(twice[q]&bit(x))>2){valid=0;break;}
       if(valid){g|=bit(x);for(int q:inc[x])spent[q]+=1+!!(twice[q]&bit(x));}
     }
     out.push_back(g);
   }
   std::sort(out.begin(),out.end(),[](B a,B b){return pop(a)>pop(b)||(pop(a)==pop(b)&&a<b);});
   out.erase(std::unique(out.begin(),out.end()),out.end());
   if(out.size()>8)out.resize(8);
   for(B g:out)for(int q=1;q<=2*sq[L];q++)if(pop(g&support[q])+pop(g&twice[q])>2)
     throw std::runtime_error("invalid price");
   return out;
 }
 bool room(State t){
   int twicefree=2*(cap-t.count);
   for(B g:groups)if(pop(g&~t.unit)+pop(g&~t.doubleunit)>twicefree)return false;
   for(B g:gapgroups)if(pop(g&~t.global)>twicefree)return false;
   return t.count<=cap;
 }
 void put(int k,int x,int y,B rows,B cols,State t){
   ++trials;int added[M],m=0;
   for(int i=0;i<k;i++){
     int q=sq[std::abs(x-xp[i])]+sq[std::abs(y-yp[i])];
     if(have[q])continue;have[q]=true;added[m++]=q;
     t.doubleunit|=(t.unit&roles[q])|equal[q];t.unit|=roles[q];
     t.global|=gap[q];t.legs|=leg[q];t.back|=mirror[q];
     if(++t.count>cap)break;
   }
   if(room(t)){xp[k]=x;yp[k]=y;byrow[x]=y;dfs(k+1,rows|bit(x),cols|bit(y),t);byrow[x]=-1;}
   while(m)have[added[--m]]=false;
 }
 void dfs(int k,B rows,B cols,State s){
   ++nodes;if((nodes&4095)==0 || (maxnodes&&nodes>=maxnodes))poll();
   if(k==n){
     std::cout<<"WITNESS shard="<<shard<<" count="<<s.count<<" p=";
     for(int r=0;r<n;r++)std::cout<<(r?" ":"")<<byrow[r];std::cout<<std::endl;throw Found{};
   }
   if(k<4){
     int x[]={0,L,1,L-1},y[]={0,L,1+shard/(L-1),1+shard%(L-1)};
     if(!(rows&bit(x[k]))&&!(cols&bit(y[k])))put(k,x[k],y[k],rows,cols,s);
     return;
   }
   B freeR=all^rows,freeC=all^cols, choices=freeC;
   int r=__builtin_ctzll(freeR),budget=cap-s.count;
   // Look for a compulsory row whose distances to b+1 selected anchors
   // are all absent from the present palette. It must use a perpendicular bisector.
   if(k>budget){
     B seen[M],hits[M+1]{};hits[0]=all;
     for(int i=0;i<k;i++){
       seen[i]=(s.legs<<xp[i])|(s.back>>(L-xp[i]));
       B blind=all & ~seen[i];
       for(int j=std::min(i+1,budget+1);j>0;j--)hits[j]|=hits[j-1]&blind;
     }
     B test=freeR&hits[budget+1];
     while(test){
       int a=__builtin_ctzll(test);test&=test-1;int fixed[M],m=0;
       for(int i=0;i<k&&m<=budget;i++)if(!(seen[i]&bit(a)))fixed[m++]=i;
       B ys=0;
       for(int i=0;i<m;i++)for(int j=0;j<i;j++){
         int u=fixed[i],v=fixed[j],dv=yp[v]-yp[u];
         int top=sq[xp[v]]+sq[yp[v]]-sq[xp[u]]-sq[yp[u]]-2*a*(xp[v]-xp[u]);
         int bot=2*dv;
         if(top%bot==0){int b=top/bot;if(b>=0&&b<n)ys|=bit(b);}
       }
       ys&=freeC;if(!ys)return;
       if(pop(ys)<pop(choices)){choices=ys;r=a;if(pop(ys)==1)break;}
     }
   }
   while(choices){int y=__builtin_ctzll(choices);choices&=choices-1;put(k,r,y,rows,cols,s);}
 }
 int run(){
   try{for(shard=lo;shard<hi;shard++){
     poll();B startnodes=nodes;dfs(0,0,0,{});
     std::cout<<"CLOSED shard="<<shard<<" p1="<<1+shard/(L-1)<<" p_penultimate="<<1+shard%(L-1)
              <<" nodes="<<nodes-startnodes<<" elapsed="<<elapsed()<<std::endl;
   }}catch(Timeout&){std::cout<<"INCOMPLETE first_open_shard="<<shard<<" nodes="<<nodes<<" trials="<<trials<<" elapsed="<<elapsed()<<std::endl;return 2;}
   catch(Found&){return 10;}
   std::cout<<"COMPLETE shards=["<<lo<<","<<hi<<") nodes="<<nodes<<" trials="<<trials<<" elapsed="<<elapsed()<<std::endl;return 0;
 }
};
int main(int argc,char**argv){
 if(argc!=7){std::cerr<<"usage: corner_replay N cap lo hi seconds node-limit\n";return 1;}
 int n=std::stoi(argv[1]),c=std::stoi(argv[2]),a=std::stoi(argv[3]),b=std::stoi(argv[4]);
 double s=std::stod(argv[5]);auto m=std::stoull(argv[6]);
 if(n<4||n>M||c<0||a<0||b<=a||b>(n-2)*(n-2)||s<0)return 1;
 Job j(n,c,a,b,s,m);return j.run();
}
