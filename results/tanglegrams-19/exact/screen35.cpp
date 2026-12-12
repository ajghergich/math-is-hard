#include "laws.h"
#include <chrono>
#include <cstdint>
#include <limits>
#include <unistd.h>
#include <sys/resource.h>
using U=uint64_t;
// Batch the leaf types as (red cherry, blue cherry, mixed, red single, blue single).
using Colors=array<int,5>;
map<Colors,Set> catalog;
int red(Colors k){return 2*k[0]+k[2]+k[3];}
int blue(Colors k){return 2*k[1]+k[2]+k[4];}
const Set& alltrees(Colors k){
    auto result=catalog.try_emplace(k);
    Set& curves=result.first->second;
    if(!result.second) return curves;
    int atoms=0;
    for(auto n:k) atoms+=n;
    assert(atoms>0);
    if(atoms==1 || red(k)==0 || blue(k)==0){
        curves.push_back(zero);
        return curves;
    }
    // Walk proper subvectors as a mixed-radix counter. Keep one orientation.
    Colors u={},v={};
    for(;;){
        int i=4;
        while(i>=0 && u[i]==k[i]){u[i]=0; --i;}
        if(i<0) break;
        ++u[i];
        for(int j=0;j<5;++j) v[j]=k[j]-u[j];
        if(v<u) break;
        int d=abs(red(u)*blue(v)-red(v)*blue(u));
        for(L a:alltrees(u)) for(L b:alltrees(v)) add(curves,append(a,b,d));
    }
    assert(!curves.empty());
    return curves;
}
struct Entry { int a,b,k,charge; };
vector<Entry> option[21][21];
struct Tree {int left=0,right=0,n=1,c=0,fee[11]={};};
vector<Tree> trees(1);
vector<int> level[21];
void combine(int x,int y){
    const Tree &a=trees[x], &b=trees[y];
    Tree t;
    t.left=x; t.right=y;
    t.n=a.n+b.n; t.c=(t.n==2)?1:a.c+b.c;
    fill(t.fee,t.fee+11,inf);
    for(const Entry& e:option[a.n][b.n]){
        int v=e.charge+a.fee[e.a]+b.fee[e.b];
        t.fee[e.k]=min(t.fee[e.k],v);
    }
    for(int i=0;2*i<=t.n;++i) assert(t.fee[i]<inf);
    level[t.n].push_back((int)trees.size());
    trees.push_back(t);
}
void build(){
    for(int a=1;a<=10;++a) for(int b=a;a+b<=19;++b){
        for(int i=0;i<=a/2;++i) for(int j=0;j<=b/2;++j)
        for(int z=0;2*i+z<=a && 2*j+z<=b;++z){
            int v=z*one+smallest(alltrees({i,j,z,a-2*i-z,b-2*j-z}));
            option[a][b].push_back({i,j,i+j+z,v});
        }
    }
    trees.reserve(600000);
    level[1].push_back(0);
    for(int s=2;s<=19;++s) for(int a=1;2*a<=s;++a)
        for(int i:level[a]) for(int j:level[s-a]) if(i<=j) combine(i,j);
}
using Conditional=map<int,Set>;
unordered_map<int,Conditional> fixedtrees;
const Conditional& fixed(int id,int r){
    auto found=fixedtrees.try_emplace(21*id+r);
    auto& options=found.first->second;
    if(!found.second) return options;
    const auto& t=trees[id];
    if(t.n<=2){
        int code=t.n==1 ? 0 : (r==2 ? 11 : (r==0 ? 1 : 0));
        options[code].push_back(zero);
        return options;
    }
    int p=trees[t.left].n, q=t.n-p;
    for(int a=0;a<=p;++a) if(r>=a && r<=a+q){
        int b=r-a;
        int d=abs(a*(q-b)-b*(p-a));
        for(const auto& [x,I]:fixed(t.left,a)) for(const auto& [y,J]:fixed(t.right,b)){
            Set& dest=options[x+y];
            for(L c:I) for(L e:J) add(dest,append(c,e,d));
        }
    }
    return options;
}
string shape(int i){
    if(!i) return "x";
    return "("+shape(trees[i].left)+shape(trees[i].right)+")";
}
long usemb(){rusage u;getrusage(RUSAGE_SELF,&u);return u.ru_maxrss/1000000;}

// Compute E|X+Y+d| directly. The second difference of a hinge curve is
// the absolute-magnitude histogram. The sign of each nonzero magnitude
// is equiprobable, so the two shifts use the same symmetric law.
int at_shift(L a,int shift) {
    return shift*one+(shift<a->sum?a->excess[shift]:0);
}
int root_mean(L a,L b,int shift){
    if(shift>=a->sum+b->sum)return shift*one;
    if(a->sum>b->sum)swap(a,b);
    if(a->sum==0)return at_shift(b,shift);
    int previous=one;
    U total=0;
    for(int h=0;h<=a->sum;++h){
        int above=h==a->sum?0:a->excess[h]-a->excess[h+1];
        int count=previous-above;
        if(count)total+=U(count)*(at_shift(b,shift+h)+at_shift(b,abs(shift-h)));
        previous=above;
    }
    assert(total%(2*one)==0);
    return (int)(total/(2*one));
}

constexpr int root_full=19, marks=11, root_codes=marks*marks;
using Fees=array<int,root_codes>;
Fees low_fee[10][10];
int min_fee[10][10];
struct Price { int code, cost; };
struct PriceRange { uint32_t offset=UINT32_MAX; uint32_t length=0; };
vector<Price> root_costs;
vector<array<PriceRange,10>> root_ranges;
int first_full;
U root_tables=0, root_merges=0;

PriceRange build_root(int x,int k) {
    auto &slot=root_ranges[x-first_full][k];
    if(slot.offset!=UINT32_MAX)return slot;
    ++root_tables;
    const auto& t=trees[x];
    const int p=trees[t.left].n;
    auto& lower=low_fee[k][t.c];
    Fees best;
    best.fill(inf);
    for(int r=max(0,p+k-root_full);r<=min(p,k);++r){
        int d=abs(root_full*r-p*k);
        if(d*one+min_fee[k][t.c]>cap)continue;
        for(const auto& [a,as]:fixed(t.left,r))
        for(const auto& [b,bs]:fixed(t.right,k-r)){
            int code=a+b;
            int cut=(t.c-code/marks-code%marks)*one;
            int limit=min(best[code]-1,cap-lower[code]);
            if(d*one+cut>limit)continue;
            for(L la:as) for(L lb:bs){
                if(max(la->excess[0],lb->excess[0])+cut>limit)continue;
                ++root_merges;
                int value=cut+root_mean(la,lb,d);
                if(value<=limit){
                    best[code]=value;
                    limit=value-1;
                }
            }
        }
    }
    assert(root_costs.size()<UINT32_MAX-root_codes);
    slot.offset=(uint32_t)root_costs.size();
    for(int code=0;code<root_codes;++code){
        if(best[code]<inf)root_costs.push_back({code,best[code]});
    }
    slot.length=(uint32_t)root_costs.size()-slot.offset;
    return slot;
}
bool fits_root(PriceRange range,int y){
    const auto &a=trees[trees[y].left],&b=trees[trees[y].right];
    for(uint32_t u=range.offset;u<range.offset+range.length;++u){
        const auto [c,v]=root_costs[u];
        if(v+a.fee[c/marks]+b.fee[c%marks]<=cap)return true;
    }
    return false;
}
// Name marked projections by the IDs of the children with no orientation.
#include <cstdint>
#include <cstring>
#include <tuple>
struct Node{int a,b,n,m;};
vector<Node> P={{0,0,0,0},{0,0,1,0},{1,1,2,1}};
unordered_map<U,int> parents;
int combine_p(int a,int b){
    if(!a || !b)return a+b;
    if(b<a)swap(a,b);
    auto h=parents.try_emplace((U(a)<<32)+b,(int)P.size());
    if(h.second)P.push_back({a,b,P[a].n+P[b].n,P[a].m+P[b].m});
    return h.first->second;
}
vector<int> set_id;
void init_proj(){
    for(const Tree&t:trees)set_id.push_back(t.n<=2?t.n:combine_p(set_id[t.left],set_id[t.right]));
}
struct Split {int i,j; L law;};
using Opts=vector<Split>;
unordered_map<U,Opts> pieces;
size_t structure_size=0;
const Opts& splits(int t,int k){
    Node v=P[t];
    assert(k>=0 && k<=v.n);
    auto h=pieces.try_emplace(U(t)*20+k);
    auto &out=h.first->second;
    if(!h.second)return out;
    if(t<=2 || k==0 || k==v.n) {
        out.push_back({k==v.n?t:k,k==0?t:v.n-k,zero});
        return out;
    }
    int p=P[v.a].n;
    for(int r=max(0,p+k-v.n);r<=min(p,k);++r){
        if(v.a==v.b && r>k-r)continue;
        int z=abs(r*v.n-p*k);
        const auto& A=splits(v.a,r);
        const auto& B=splits(v.b,k-r);
        for(size_t i=0;i<A.size();++i) for(size_t j=(&A==&B?i:0);j<B.size();++j){
            auto x=A[i],y=B[j];
            out.push_back({combine_p(x.i,y.i),combine_p(x.j,y.j),append(x.law,y.law,z)});
        }
    }
    structure_size+=out.size();
    return out;
}
struct Part {int c,x,y;};
struct Block {int i,j; vector<Part> parts;};
using Blocks=vector<Block>;
unordered_map<U,Blocks> groups;
long long part_counts[21]={},part_calls[21]={},entry_counts[21]={};
size_t group_parts=0;
Blocks make_blocks(int t,int k){
    const Node v=P[t]; const int p=P[v.a].n;
    map<int,vector<Part>> all;
    ++part_calls[v.n];
    for(int r=max(0,p+k-v.n);r<=min(p,k);++r){
        if(v.a==v.b && r>k-r)continue;
        int z=abs(r*v.n-p*k);
        bool at_root=v.n==root_full;
        if(at_root && z*one+min_fee[k][v.m]>cap)continue;
        const auto& A=splits(v.a,r);
        const auto& B=splits(v.b,k-r);
        for(size_t i=0;i<A.size();++i) for(size_t j=(&A==&B?i:0);j<B.size();++j){
            auto x=A[i],y=B[j]; ++part_counts[v.n];
            int lm=P[x.i].m+P[y.i].m,rm=P[x.j].m+P[y.j].m;
            int ch=(v.m-lm-rm)*one;
            int code=lm*marks+rm;
            int fee=at_root?low_fee[k][v.m][code]:0;
            if(at_root && (z*one+ch+fee>cap))continue;
            int mean;
            if(at_root)mean=root_mean(x.law,y.law,z);
            else mean=z>=x.law->sum+y.law->sum?z*one:append(x.law,y.law,z)->excess[0];
            int price=mean+ch;
            if(at_root && price+fee>cap)continue;
            all[code].push_back({price,combine_p(x.i,y.i),combine_p(x.j,y.j)});
        }
    }
    Blocks output;
    for(auto& [n,parts]:all){
        sort(parts.begin(),parts.end(),[](Part a,Part b){return tie(a.c,a.x,a.y)<tie(b.c,b.x,b.y);});
        parts.erase(unique(parts.begin(),parts.end(),[](Part a,Part b){return tie(a.c,a.x,a.y)==tie(b.c,b.x,b.y);}),parts.end());
        output.push_back({n/11,n%11,std::move(parts)});
    }
    return output;
}
const Blocks& blocks(int t,int k){
    U key=U(t)*20+k;
    auto it=groups.find(key);
    if(it!=groups.end())return it->second;
    auto result=groups.emplace(key,make_blocks(t,k)).first;
    for(const Block& block:result->second)group_parts+=block.parts.capacity();
    return result->second;
}
// For each lower state cache its exact least expected score.
unordered_map<U,int> answer;
int score(int x,int y);
int calculate(int y,const Blocks& prices,int cutoff,bool any){
    auto a=trees[y].left,b=trees[y].right;
    const auto& A=trees[a]; const auto& B=trees[b];
    int best=cutoff+1;
    for(auto& block:prices){
        int firsta=A.fee[block.i],firstb=B.fee[block.j],sum=firsta+firstb;
        for(auto [cost,i,j]:block.parts){
            if(cost+sum>=best)break;
            ++entry_counts[trees[y].n];
            int left=score(i,a);
            if(left+cost+firstb>=best)continue;
            int value=cost+left+score(j,b);
            if(value<best){best=value;if(any)return best;}
        }
    }
    return best;
}
int score(int x,int y){
    const Tree& t=trees[y];assert(t.n==P[x].n);
    if(t.n<=2)return (t.n-1)*one;
    U key=(U(x)<<32)+y;
    auto it=answer.find(key);
    if(it!=answer.end())return it->second;
    int b=calculate(y,blocks(x,trees[t.left].n),inf-1,false);
    assert(b>=t.fee[P[x].m] && b<inf);
    answer.emplace(key,b);
    return b;
}
struct Survivor{int x,y,forward;};
vector<int> baskets[10][10][10];
int root_left(int x){return trees[trees[x].left].n;}

void make_baskets() {
    for(auto &a:low_fee)for(auto &b:a)b.fill(inf);
    for(int y:level[root_full]){
        const auto &t=trees[y], &a=trees[t.left], &b=trees[t.right];
        const int k=a.n;
        for(int c=1;c<=9;++c){
            if(t.fee[c]>cap)continue;
            baskets[t.c][c][k].push_back(y);
            auto& row=low_fee[k][c];
            for(int i=0;2*i<=a.n;++i)for(int j=0;2*j<=b.n && i+j<=c;++j){
                int charge=a.fee[i]+b.fee[j];
                int &best=row[i*marks+j];
                best=min(best,charge);
            }
        }
    }
    for(int k=1;k<=9;++k)for(int c=1;c<=9;++c)
        min_fee[k][c]=*min_element(low_fee[k][c].begin(),low_fee[k][c].end());
}

void reclaim(){
    if(laws.size()>250000 || fixedtrees.size()>100000){
        pieces.clear();structure_size=0;
        fixedtrees.clear();catalog.clear();
        laws.clear();zero=obtain("");
    }
    if(structure_size>650000){pieces.clear();structure_size=0;}
    if(group_parts>4000000 || groups.size()>25000){groups.clear();group_parts=0;}
    if(answer.size()>3200000)answer.clear();
    if(parents.size()>2800000){
        groups.clear();group_parts=0;
        pieces.clear();structure_size=0;answer.clear();
        parents.clear();P.resize(3);set_id.clear();init_proj();
    }
    if(usemb()>1450){fprintf(stderr,"Peak RSS memory stop\n");exit(2);}
}
int main(int argc,char**argv){
    if(argc!=4 && argc!=5){
        fprintf(stderr,"Usage: %s CAP OUTPUT SECONDS [19-LEAF OUTER PREFIX]\n",argv[0]);return 2;
    }
    setvbuf(stdout,nullptr,_IOLBF,0);
    alarm(atoi(argv[3]));
    cap=atoi(argv[1])*one;
    assert(cap==31*one || cap==33*one || cap==35*one);
    controls();
    for(auto w:{string{1},string{2,3,3},string{2,2,5,7,8},string{1,1,2,4,4,4,6,8,11}})
        for(auto v:{string{},string{3},string{3,4,5},string{1,2,4,8}}){
            auto a=obtain(w),b=obtain(v);
            for(int d=0;d<=40;++d)assert(root_mean(a,b,d)==append(a,b,d)->excess[0]);
        }
    build();init_proj();make_baskets();
    assert(level[19].size()==127912);
    first_full=level[19].front();root_ranges.resize(level[19].size());
    catalog.clear();
    vector<Survivor> forward;
    U first=0,root=0,kept=0;
    size_t visited=0;
    size_t prefix=argc==5?strtoull(argv[4],nullptr,10):level[19].size();
    assert(prefix>0 && prefix<=level[19].size());
    const auto begin=chrono::steady_clock::now();
    for(int x:level[19]){
        if(visited==prefix)break;
        const int c=trees[x].c, p=root_left(x);
        for(int k=1;k<=9;++k){
            PriceRange tab;
            Blocks choices;
            bool made_choices=false;
            for(int b=c;b<=9;++b){
                if(trees[x].fee[b]>cap)continue;
                auto& targets=baskets[b][c][k];
                auto start=b==c?lower_bound(targets.begin(),targets.end(),x):targets.begin();
                first+=targets.end()-start;
                if(start==targets.end())continue;
                if(tab.offset==UINT32_MAX)tab=build_root(x,k);
                if(tab.length==0)continue;
                for(auto it=start;it!=targets.end();++it){
                    int y=*it;
                    if(!fits_root(tab,y))continue;
                    if(!fits_root(build_root(y,p),x))continue;
                    ++root;
                    if(!made_choices){choices=make_blocks(set_id[x],k);made_choices=true;}
                    int d=calculate(y,choices,cap,false);
                    if(d<=cap){
                        forward.push_back({x,y,d});
                        if(forward.size()>8000000){fprintf(stderr,"Forward memory stop\n");return 2;}
                    }
                }
            }
            reclaim();
        }
        ++visited;
        if(visited%4096==0 || visited==prefix){
            double seconds=chrono::duration<double>(chrono::steady_clock::now()-begin).count();
            printf("Forward %zu/%zu Fee %llu Root %llu D %zu tables %llu prices %zu merges %llu laws %zu projected %zu answers %zu MB %ld s %.2f\n",
                visited,prefix,(unsigned long long)first,(unsigned long long)root,forward.size(),
                (unsigned long long)root_tables,root_costs.size(),(unsigned long long)root_merges,laws.size(),P.size(),answer.size(),usemb(),seconds);
        }
    }
    fixedtrees.clear();catalog.clear();
    root_costs.clear();root_costs.shrink_to_fit();
    sort(forward.begin(),forward.end(),[](const auto& u,const auto& v){
        return make_tuple(u.y,root_left(u.x),u.x)<make_tuple(v.y,root_left(v.x),v.x);
    });
    FILE* out=fopen(argv[2],"w");
    if(!out){perror(argv[2]);return 2;}
    // IDs follow the deterministic enumeration. Text mode prints both shapes.
    bool as_ids=string(argv[2]).ends_with(".tsv");
    int source=-1,k=-1;
    Blocks choices;
    for(auto [x,y,d]:forward){
        int p=root_left(x);
        if(source!=y || k!=p){
            reclaim();
            choices=make_blocks(set_id[y],p);source=y;k=p;
        }
        int e=calculate(x,choices,cap,false);
        if(e<=cap){
            if(as_ids)fprintf(out,"%d\t%d\t%d\t%d\n",x,y,d,e);
            else fprintf(out,"%s %s %d %d\n",shape(x).c_str(),shape(y).c_str(),d,e);
            ++kept;
            if(kept%4096==0){
                if(fflush(out)!=0){perror(argv[2]);return 2;}
                if(ftell(out)>110000000){fprintf(stderr,"Output size stop\n");return 2;}
                printf("Reverse survivors %llu MB %ld\n",(unsigned long long)kept,usemb());
            }
        }
    }
    if(fclose(out)!=0){perror(argv[2]);return 2;}
    printf("Counts (%zu/%zu source trees): %llu -> %llu -> %zu -> %llu MB %ld\n",
        visited,level[19].size(),(unsigned long long)first,(unsigned long long)root,forward.size(),(unsigned long long)kept,usemb());
    for(int i=3;i<=19;++i)printf("n=%d blocks %lld parts %lld tests %lld\n",i,part_calls[i],part_counts[i],entry_counts[i]);
}
