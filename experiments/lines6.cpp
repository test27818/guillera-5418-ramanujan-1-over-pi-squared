// Enumerate exponent matrices of six distinct pole lines. Homogeneous degree 6.
// g++ -std=c++17 -O3 lines6.cpp -o lines6; ./lines6 > candidates.txt
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include <string>
#include <set>
#include <ctime>
using namespace std;
using V=array<int,6>;
using M=array<V,6>;
vector<V> cols;
vector<V> stabilizer;
vector<int> allowed[32];
bool plain[6][6],multi[6],can[462][462];
vector<vector<int>> completed[6];
M cur;
V ci;
int typo;
long long total,skip;
int pair_value(V c,V d){
    int m=10,n=0;
    for(int k=0;k<6;k++)if(c[k]==0){
        if(d[k]<m)m=d[k],n=1;
        else if(d[k]==m)++n;
    }
    return n>1;
}
bool test_block(const vector<int>&v){
    V sums{};
    for(int i:v)for(int j=0;j<6;j++)sums[j]+=cur[i][j];
    for(int i:v)if(!pair_value(cur[i],sums))return false;
    return true;
}
void check(){
    ++total;
    M rs{};
    V flat{1,1,1,1,1,1};
    for(int i=0;i<6;i++){
        for(int j=0;j<6;j++)rs[i][j]=cur[j][i];
        if(rs[i]==flat || (i&&rs[i]==rs[i-1]))return;
    }
    for(auto &v:stabilizer){
        M tmp;
        for(int i=0;i<6;i++)for(int j=0;j<6;j++)tmp[i][j]=rs[i][v[j]];
        sort(tmp.begin(),tmp.end());
        if(tmp<rs)return;
    }
    ++skip;
    cout<<typo<<" ";
    for(auto r:rs)for(int x:r)cout<<x;
    cout<<'\n';
}
void go(int dep,V remaining,int mask){
    auto offer=[&](int id){
        auto &q=cols[id];
        for(int i=0;i<6;i++)if(q[i]>remaining[i])return;
        if(!multi[dep]&&count(q.begin(),q.end(),0)==2)return;
        for(int i=0;i<dep;i++)if(plain[i][dep]&&!can[ci[i]][id])return;
        cur[dep]=q;ci[dep]=id;
        for(const auto&v:completed[dep])if(!test_block(v))return;
        if(dep==5){check();return;}
        auto newrem=remaining;
        for(int i=0;i<6;i++)newrem[i]-=q[i];
        int mm=mask;for(int i=0;i<5;i++)if(q[i]!=q[i+1])mm|=(1<<i);
        go(dep+1,newrem,mm);
    };
    if(dep==5){
        auto it=lower_bound(cols.begin(),cols.end(),remaining);
        if(it!=cols.end()&&*it==remaining)offer(it-cols.begin());
    }else{
        for(int i:allowed[mask])offer(i);
    }
}
void init(int d,const vector<vector<int>>&blocks){
    typo=d;
    for(int i=0;i<6;i++){
        for(int j=0;j<6;j++)plain[i][j]=true;
        multi[i]=false;completed[i].clear();
    }
    set<set<int>> record;
    for(auto&v:blocks){
        for(int i:v){
            multi[i]=true;
            for(int j:v)plain[i][j]=false;
        }
        completed[*max_element(v.begin(),v.end())].push_back(v);
        record.emplace(v.begin(),v.end());
    }
    stabilizer.clear();
    V perm={0,1,2,3,4,5};
    do{
        bool ok=true;
        for(auto &v:blocks){
            set<int> w;
            for(int i:v)w.insert(perm[i]);
            if(!record.count(w)){ok=false;break;}
        }
        if(ok)stabilizer.push_back(perm);
    }while(next_permutation(perm.begin(),perm.end()));
    total=skip=0;
    auto start=clock();
    go(0,V{6,6,6,6,6,6},0);
    cout.flush();
    cerr<<d<<" seen="<<total<<" canonical="<<skip<<" time="<<double(clock()-start)/CLOCKS_PER_SEC<<endl;
}
int main(){
    for(int a=0;a<=6;a++)for(int b=0;b<=6-a;b++)for(int c=0;c<=6-a-b;c++)
    for(int d=0;d<=6-a-b-c;d++)for(int e=0;e<=6-a-b-c-d;e++){
        V v={a,b,c,d,e,6-a-b-c-d-e};
        if(count(v.begin(),v.end(),0)<2)continue;
        cols.push_back(v);
    }
    for(int i=0;i<int(cols.size());i++){
        for(int j=0;j<int(cols.size());j++)can[i][j]=pair_value(cols[i],cols[j])&&pair_value(cols[j],cols[i]);
        for(int mask=0;mask<32;mask++){
            bool ok=true;
            for(int j=0;j<5;j++)if(!(mask>>j&1) && cols[i][j]>cols[i][j+1])ok=false;
            if(ok)allowed[mask].push_back(i);
        }
    }
    init(0,{});
    init(1,{{0,1,2}});
    init(2,{{0,1,2},{3,4,5}});
    init(3,{{0,1,2},{0,3,4}});
    init(4,{{0,1,2},{0,3,4},{1,3,5}});
    init(5,{{0,1,2},{0,3,4},{1,3,5},{2,4,5}});
    init(6,{{0,1,2,3}});
    init(7,{{0,1,2,3},{0,4,5}});
}
