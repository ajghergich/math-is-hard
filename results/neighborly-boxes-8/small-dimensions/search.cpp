#include <cstdio>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include <set>
#include <array>
#include <string>
#include <chrono>
using namespace std;
constexpr int words64=35, limitWords=words64*64;
int used,d,n,t,r,sideGroups; vector<string> words; vector<int> zeros,ones; uint64_t nodes=0; double limitTime; auto startTime=chrono::steady_clock::now();
struct Bits {
    uint64_t b[words64]{};
    void set(int i){b[i/64]|=1ull<<(i%64);} void erase(int i){b[i/64]&=~(1ull<<(i%64));}
    bool has(int i)const{return (b[i/64]>>(i%64))&1;}
    int count()const{int c=0;for(int i=0;i<used;i++)c+=__builtin_popcountll(b[i]);return c;}
    int first()const{for(int i=0;i<used;i++)if(b[i])return 64*i+__builtin_ctzll(b[i]);return -1;}
    int last()const{for(int i=used-1;i>=0;i--)if(b[i])return 64*i+63-__builtin_clzll(b[i]);return -1;}
    Bits intersect(const Bits&other)const{Bits x;for(int i=0;i<used;i++)x.b[i]=b[i]&other.b[i];return x;}
    void remove(const Bits&other){for(int i=0;i<used;i++)b[i]&=~other.b[i];}
    bool meets(const Bits&other)const{for(int i=0;i<used;i++)if(b[i]&other.b[i])return true;return false;}
};
vector<Bits> adj,groups;vector<uint16_t> certificate;int selected[30];
Bits trim(Bits rest,int classes){
    for(int color=0;color<classes;color++){
        Bits available=rest;int first=available.first();if(first<0)return rest;
        do{rest.erase(first);available.erase(first);available.remove(adj[first]);first=available.first();}while(first>=0);
    }
    return rest;
}
void walk(Bits pool,Bits sel,int depth){
    nodes++;
    if((nodes&255)==0 && chrono::duration<double>(chrono::steady_clock::now()-startTime).count()>limitTime)throw 1;
    if(depth==n){for(int i=0;i<n;i++)printf(" %s",words[selected[i]].c_str());puts("");throw 2;}
    int best=limitWords+1,key=-1;Bits split;
    auto consider=[&](int g,int need){
        if(need<=0||best==0)return;
        Bits candidates=pool.intersect(groups[g]);int count=candidates.count();
        if(need==1&&count>=best)return;
        if(count<need){split=Bits{};best=0;key=g;return;}
        Bits rem=trim(candidates,need-1);count=rem.count();
        if(count<best){best=count;key=g;split=rem;}
    };
    for(int g=1;g<sideGroups;g++)consider(g,t-sel.intersect(groups[g]).count());
    for(int h=0;h<depth&&best>0;h++){
        int i=selected[h];int mask=zeros[i]|ones[i];while(mask){int j=__builtin_ctz(mask);mask&=mask-1;int g=sideGroups+i*d+j;if(!sel.meets(groups[g]))consider(g,1);}
    }
    consider(0,n-depth);
    certificate.push_back(key);
    set<array<int,7>> orbits;
    while(int ii=split.last()+1){
        int i=ii-1;split.erase(i);
        if(depth<=3){
            array<int,7> signature{};
            for(int j=0;j<d;j++){
                int direct=0,reverse=0;
                for(int h=0;h<=depth;h++){
                    char digit=words[h==depth?i:selected[h]][j];
                    direct=direct*3+(digit=='*'?2:digit-'0');
                    reverse=reverse*3+(digit=='*'?2:'1'-digit);
                }
                signature[j]=min(direct,reverse);
            }
            sort(signature.begin(),signature.begin()+d);
            if(!orbits.insert(signature).second)continue;
        }else pool.erase(i);
        Bits ns=sel;ns.set(i);selected[depth]=i;walk(pool.intersect(adj[i]),ns,depth+1);
    }
}
int main(int argc,char**argv){
    if(argc!=7)return 3;
    d=atoi(argv[1]);n=atoi(argv[2]);int prev=atoi(argv[3]);t=max(0,n-prev);r=atoi(argv[4]);limitTime=atof(argv[5]);
    if(d<1||d>7||n<2||n>28||r<1||r>d||n>(1<<r)||r*(t+1)>2*(n-1))return 4;
    string root=string(r,'0')+string(d-r,'*');
    words={root};int power=1;for(int j=0;j<d;j++)power*=3;
    for(int code=0;code<power;code++){int x=code,s=0,conf=0;string w;for(int j=0;j<d;j++){char c="01*"[x%3];x/=3;w+=c;s+=c!='*';conf+=j<r&&c=='1';}if(s<=r&&conf>=1&&conf<=2)words.push_back(w);}
    sort(words.begin()+1,words.end(),[](const string&a,const string&b){int wa=count(a.begin(),a.end(),'*'),wb=count(b.begin(),b.end(),'*');return wa==wb?a<b:wa>wb;});
    int m=words.size();used=(m+63)/64;if(used>words64)return 5;
    sideGroups=1+2*d;groups.resize(sideGroups+d*m);adj.resize(m);zeros.resize(m);ones.resize(m);
    for(int i=0;i<m;i++){groups[0].set(i);for(int j=0;j<d;j++){char c=words[i][j];if(c=='*')continue;groups[1+2*j+c-'0'].set(i);(c=='0'?zeros[i]:ones[i])|=1<<j;}}
    for(int i=0;i<m;i++)for(int h=0;h<m;h++){int mask=(zeros[i]&ones[h])|(ones[i]&zeros[h]),k=__builtin_popcount(mask);if(k==1||k==2)adj[i].set(h);if(k==1)groups[sideGroups+i*d+__builtin_ctz(mask)].set(h);}
    Bits sel;sel.set(0);selected[0]=0;
    printf("case d=%d n=%d prev=%d root=%d candidate_words=%d limit=%.2f\n",d,n,prev,r,m-1,limitTime);fflush(stdout);
    startTime=chrono::steady_clock::now();int status=0;
    try{walk(adj[0],sel,1);}catch(int e){status=e;}
    if(!status){FILE*out=fopen(argv[6],"wb");if(!out)return 6;for(int k:certificate){fputc(k%256,out);fputc(k/256,out);}fclose(out);}
    printf("%s nodes=%llu seconds=%.4f\n",status==0?"COMPLETE":status==1?"TIMEOUT":"WITNESS",(unsigned long long)nodes,chrono::duration<double>(chrono::steady_clock::now()-startTime).count());return status;
}
