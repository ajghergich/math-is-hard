// Exact expectations via the distribution of the absolute partial sum.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
constexpr int one=1<<19, inf=1000*one; int cap=31*one;
struct Law {
    string weights;
    int sum;
    int excess[101]={}; // E(max(|Z|-t,0)) times 2^19.
    explicit Law(const string& w) : weights(w), sum(0) {
        assert(w.size()<=19);
        int mass[101]={one}, next[101];
        for(int v:w){
            assert(v>0 && sum+v<=100);
            fill(next,next+sum+v+1,0);
            for(int a=0;a<=sum;++a) if(mass[a]){
                int m=mass[a]/2;
                assert(2*m==mass[a]);
                next[a+v]+=m;
                next[abs(a-v)]+=m;
            }
            sum+=v;
            copy(next,next+sum+1,mass);
        }
        int above=0;
        excess[sum]=0;
        for(int i=sum;i>0;--i){
            above+=mass[i];
            excess[i-1]=excess[i]+above;
        }
        assert(above+mass[0]==one);
    }
    bool no_larger(const Law& other) const {
        if(sum>other.sum) return false;
        for(int t=0;t<sum;++t) if(excess[t]>other.excess[t]) return false;
        return true;
    }
};
using L=const Law*;
unordered_map<string,Law> laws;
L obtain(const string& w){
    auto it=laws.find(w);
    if(it!=laws.end()) return &it->second;
    assert(laws.size()<1150000);
    return &laws.emplace(w, Law(w)).first->second;
}
L zero=obtain("");
L append(L a,L b,int v){
    string w=a->weights+b->weights;
    if(v) w.push_back((char)v);
    sort(w.begin(),w.end());
    return obtain(w);
}
using Set=vector<L>;
void add(Set& s,L v){
    for(L u:s) if(u==v || u->no_larger(*v)) return;
    s.erase(remove_if(s.begin(),s.end(),[v](L u){return v->no_larger(*u);}),s.end());
    s.push_back(v);
}
int smallest(const Set& s){
    int v=inf;
    for(L a:s) v=min(v,a->excess[0]);
    assert(v<inf);
    return v;
}
void controls(){
    for(auto w:{string{1},string{2,3,3},string{2,2,5,7,8},string{1,1,2,4,4,4,6,8,11}}){
        L a=obtain(w);
        for(int t=0;t<=a->sum;++t){
            int total=0;
            for(int m=0;m<(1<<(int)w.size());++m){
                int z=t;
                for(int i=0;i<(int)w.size();++i) z+=(m>>i&1)?w[i]:-w[i];
                total+=abs(z);
            }
            assert(total*(one>>w.size())==a->excess[t]+t*one);
        }
    }
    L a=obtain(string{2,2}), b=obtain(string{3});
    assert(a->excess[0]<b->excess[0] && !a->no_larger(*b) && !b->no_larger(*a));
    Set test;
    add(test,a); add(test,b); assert(test.size()==2);
    add(test,zero); assert(test.size()==1 && test.front()==zero);
}
