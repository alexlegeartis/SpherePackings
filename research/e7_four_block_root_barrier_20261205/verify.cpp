#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

// The only alphabet input is the E7/2E7 depth table in the README.
namespace {
using Word = std::array<int,4>;
using Bits = std::array<std::uint64_t,13>;
int mul[64][64], norm9[64], trace[64];
std::array<int,8192> depth;
std::array<int,8192> deep_counts{};
std::uint64_t nodes=0, tests=0;
std::vector<Bits> adjacency;

int first(const Bits& b) {
    for (int i=0;i<13;i++) if(b[i]) return 64*i+__builtin_ctzll(b[i]);
    return -1;
}
void remove(Bits& b,int i){b[i/64]&=~(1ULL<<(i%64));}
void insert(Bits& b,int i){b[i/64]|=1ULL<<(i%64);}

// Each greedy color class is an independent set. Its index bounds the
// clique size in the prefix ending at any vertex of that color.
bool color_clique(Bits active,int need) {
    ++nodes;
    if(need==0)return true;
    std::array<int,832> order{}, colors{};
    int total=0,color=0;
    for(Bits left=active;first(left)>=0;){
        ++color;
        Bits independent=left;
        for(int i;(i=first(independent))>=0;){
            remove(left,i);
            remove(independent,i);
            for(int j=0;j<13;j++) independent[j]&=~adjacency[i][j];
            order[total]=i;
            colors[total++]=color;
        }
    }
    for(int p=total-1;p>=0;p--){
        if(colors[p]<need)return false;
        const int i=order[p];
        Bits candidate=active;
        for(int j=0;j<13;j++)candidate[j]&=adjacency[i][j];
        if(color_clique(candidate,need-1))return true;
        remove(active,i);
    }
    return false;
}

// Normalize one clique member to zero before calling this routine.
// The vector is sorted by construction; use only the suffix after a
// chosen member, so every potential clique is considered once.
bool clique(const std::vector<int>& a, int need, int twist) {
    ++nodes;
    if (need == 0) return true;
    if (static_cast<int>(a.size()) < need) return false;
    if (need == 1) return true;
    for (int i=0; i+need<=static_cast<int>(a.size()); ++i) {
        std::vector<int> b;
        for (int j=i+1; j<static_cast<int>(a.size()); ++j) {
            const int z=a[i]^a[j];
            if (depth[z]>=6 && depth[z^twist]>=6) b.push_back(a[j]);
        }
        if (clique(b,need-1,twist)) return true;
    }
    return false;
}

void model(const Word& a, const Word& lambda) {
    depth.fill(6);
    depth[0]=0;
    std::array<std::vector<int>,4> roots;
    for(int i=0;i<4;i++) for(int x=1;x<64;x++) {
        const int e=trace[mul[lambda[i]][norm9[x]]]^1;
        const int s=x+64*mul[a[i]][x]+4096*e;
        roots[i].push_back(s);
        depth[s]=std::min(depth[s],2);
        depth[s^4096]=std::min(depth[s^4096],4);
    }
    for(int i=0;i<4;i++) for(int j=0;j<i;j++)
        for(int s:roots[i]) for(int t:roots[j])
            depth[s^t]=std::min(depth[s^t],4);

    std::vector<int> eligible;
    for(int s=1;s<8192;s++) if(depth[s]>=6) eligible.push_back(s);
    ++deep_counts[eligible.size()];
    assert(eligible.size()<=832);
    adjacency.assign(eligible.size(),Bits{});
    Bits active{};
    for(int i=0;i<static_cast<int>(eligible.size());i++) {
        insert(active,i);
        for(int j=0;j<i;j++)if(depth[eligible[i]^eligible[j]]>=6){
            insert(adjacency[i],j);insert(adjacency[j],i);
        }
    }
    assert(color_clique(active,7));  // eight vertices including zero
    assert(!color_clique(active,8)); // no nine vertices

    // For an additive root labeling, both root signs must use depth six.
    // The twist is the label of twice a coordinate unit, of norm four.
    std::array<int,8192> overlaps{};
    for(int s:eligible) for(int t:eligible) ++overlaps[s^t];
    for(int h=1;h<8192;h++) if(depth[h]>=4 && overlaps[h]>=6) {
        std::vector<int> intersection;
        for(int s:eligible) if(depth[s^h]>=6) intersection.push_back(s);
        assert(static_cast<int>(intersection.size())==overlaps[h]);
        ++tests;
        assert(!clique(intersection,6,h)); // no seven vertices in the twisted graph
    }
}
}

int main() {
    // GF(64) = GF(2)[X]/(X^6+X+1).
    for(int a=0;a<64;a++) for(int b=0;b<64;b++) {
        int p=a, q=b, s=0;
        while(q){if(q&1)s^=p;p<<=1;if(p&64)p^=67;q>>=1;}
        mul[a][b]=s;
    }
    auto power=[](int a,int e) {
        int s=1;
        while(e-- > 0) s=mul[s][a];
        return s;
    };
    std::vector<int> f8;
    for(int a=0;a<64;a++){
        if(a>0 && power(a,8)==a)f8.push_back(a);
        norm9[a]=power(a,9);
        trace[a]=a^power(a,2)^power(a,4);
        assert(power(norm9[a],8)==norm9[a]);
    }
    assert(f8.size()==7);
    for(int a:f8) assert(trace[a]<=1);

    int models=0;
    for(int p=2;p<64;p++)for(int q=p+1;q<64;q++){
        const Word a={0,1,p,q};
        // Fix lambda[0]=1. For the triple 0,1,3 the coefficient
        // of lambda[3] is norm9(0+1)=1, so it is uniquely determined.
        for(int b:f8)for(int c:f8){
            const int d=norm9[1^q]^mul[b][norm9[q]];
            if(!d)continue;
            const Word lambda={1,b,c,d};
            bool good=true;
            for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int k=j+1;k<4;k++){
                if(mul[lambda[i]][norm9[a[j]^a[k]]]^
                   mul[lambda[j]][norm9[a[i]^a[k]]]^
                   mul[lambda[k]][norm9[a[i]^a[j]]]) good=false;
            }
            if(!good)continue;
            ++models;
            model(a,lambda);
        }
    }
    assert(models==915);
    std::cout<<"PASS "<<models<<" models; every untwisted clique number is 8; "
             <<tests<<" eligible additive twist tests, no 7-clique; "
             <<nodes<<" exact recursion nodes, no cap.\n";
    for (int i=0;i<8192;i++) if (deep_counts[i])
        std::cout<<i<<" tags of depth at least six in "<<deep_counts[i]<<" models\n";
}
