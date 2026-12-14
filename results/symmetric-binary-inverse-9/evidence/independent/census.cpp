// Exact determinant and squared-adjugate census for symmetric binary matrices of order nine.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <CommonCrypto/CommonDigest.h>

namespace {
constexpr int n = 9, masks = 1 << n, prime = 509;
constexpr int graph_count = 274668;
constexpr char pinned_input[] = "839f67ecc73b1f539128694badebe27adf4f0fb1ee6d0663b7ad9868100d5123";
using Graph = std::array<int,n>; // Row i has bit j set when the edge ij is present.
using Matrix = std::array<std::array<int,n>,n>;
using Bytes = std::array<unsigned char, 8 * masks>;
struct Record { int det; unsigned h; };
struct Winner { int line, mask; Record value; };

void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}
int centered(int x) { return x > prime / 2 ? x - prime : x; }
std::array<int,prime> inverses;

void init() {
    inverses[1] = 1;
    for (int a = 2; a < prime; ++a)
        inverses[a] = prime - (prime / a) * inverses[prime % a] % prime;
}

Graph decode(const std::string& text) {
    require(text.size()==7 && text[0]=='H', "expected H and six graph6 digits");
    for (auto c : text) require(c >= 63 && c <= 126, "invalid graph6 digit");
    Graph rows{};
    int bit=0;
    for (int j=1; j<n; ++j) for (int i=0; i<j; ++i,++bit) {
        if ((text[1 + bit/6] - 63) & (32 >> (bit%6))) {
            rows[i] |= 1 << j;
            rows[j] |= 1 << i;
        }
    }
    return rows;
}

// Row operations on [A | I] over the prime field. Recover each integer
// cofactor from det(A) A^-1 modulo 509, using the binary Hadamard bounds.
int eliminate(const Graph& graph, int mask, Matrix& adj) {
    int rows[n];
    for (int i=0; i<n; ++i) {
        rows[i] = graph[i] | (mask & (1 << i));
        if (rows[i] == 0) return 0;
        for (int j=0; j<i; ++j) if (rows[j]==rows[i]) return 0;
    }
    int aug[n][2*n]{};
    for (int i=0; i<n; ++i) {
        for (int j=0; j<n; ++j) aug[i][j] = (rows[i]>>j) & 1;
        aug[i][n+i] = 1;
    }
    int determinant=1;
    for (int k=0; k<n; ++k) {
        int pivot=k;
        while (pivot<n && aug[pivot][k]==0) ++pivot;
        if (pivot==n) return 0;
        if (pivot!=k) {
            std::swap(aug[k],aug[pivot]);
            determinant = prime-determinant;
        }
        const int a=aug[k][k];
        determinant = determinant*a % prime;
        const int inv=inverses[a];
        for (int j=k+1; j<2*n; ++j) aug[k][j]=aug[k][j]*inv % prime;
        for (int i=0; i<n; ++i) if (i!=k && aug[i][k]) {
            const int factor=prime-aug[i][k];
            for (int j=k+1; j<2*n; ++j)
                aug[i][j] = (aug[i][j] + factor*aug[k][j]) % prime;
        }
    }
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
        adj[i][j]=centered(determinant * aug[i][n+j] % prime);
    return centered(determinant);
}

unsigned sum_squares(const Matrix& adj) {
    unsigned h=0;
    for (const auto& row : adj) for (int entry : row) h += entry*entry;
    return h;
}

// Toggle diagonal k of A, changing it by delta. A is nonsingular and its
// adjugate is symmetric. All divisions by det(A) here are exact in Z.
void toggle(const Matrix& old, Matrix& adj, int k, int delta, int d, int new_d) {
    const auto& column=old[k];
    for (int i=0; i<n; ++i) {
        const int factor=delta*column[i];
        for (int j=0; j<n; ++j) {
            const int numerator = new_d*old[i][j] - factor*column[j];
            if (numerator % d != 0) throw std::logic_error("inexact adjugate update");
            adj[i][j] = numerator / d;
        }
    }
}

using Records=std::array<Record,masks>;
Records calculate(const Graph& graph) {
    std::array<Matrix,masks> adj;
    std::array<bool,masks> seen{};
    Records values{};
    int queue[masks], start=0, end=0;
    for (int seed=0; seed<masks; ++seed) {
        if (seen[seed]) continue;
        seen[seed]=true;
        const int seed_d=eliminate(graph,seed,adj[seed]);
        if (!seed_d) continue;
        values[seed]={seed_d,sum_squares(adj[seed])};
        queue[end++]=seed;
        while (start<end) {
            int mask=queue[start++];
            const int d=values[mask].det;
            for (int k=0; k<n; ++k) {
                int next=mask^(1<<k);
                if (seen[next]) continue;
                seen[next]=true;
                const int delta=(mask & (1<<k)) ? -1 : 1;
                const int new_d=d + delta*adj[mask][k][k];
                if (!new_d) continue;
                toggle(adj[mask],adj[next],k,delta,d,new_d);
                values[next]={new_d,sum_squares(adj[next])};
                queue[end++]=next;
            }
        }
    }
    return values;
}

class Digest {
    CC_SHA256_CTX ctx{};
public:
    Digest() { CC_SHA256_Init(&ctx); }
    void append(const void* ptr, size_t size) {
        CC_SHA256_Update(&ctx,ptr,static_cast<CC_LONG>(size));
    }
    std::string finish() {
        unsigned char bits[CC_SHA256_DIGEST_LENGTH];
        CC_SHA256_Final(bits,&ctx);
        std::ostringstream hex;
        for (unsigned b : bits) hex<<std::hex<<std::setw(2)<<std::setfill('0')<<b;
        return hex.str();
    }
};

void encode(Bytes& bytes,int mask, Record r) {
    uint32_t pair[2]={static_cast<uint32_t>(r.det),r.h};
    for (int j=0; j<2; ++j) for (int b=0; b<4; ++b)
        bytes[8*mask + 4*j + b] = static_cast<unsigned char>(pair[j] >> (8*b));
}

void raw_records() {
    std::string row;
    Bytes bytes;
    while (std::getline(std::cin,row)) {
        auto all=calculate(decode(row));
        for (int mask=0; mask<masks; ++mask) encode(bytes,mask,all[mask]);
        std::cout.write(reinterpret_cast<char*>(bytes.data()),bytes.size());
    }
    require(std::cin.eof() && bool(std::cout),"raw stream I/O error");
}

void controls() {
    // The order-eight winner GCRdrs, padded with one isolated vertex.
    // The first 28 off-diagonal bits are identical to its graph8.g6 bits.
    Graph empty=decode("H??????"), padded=decode("HCRdrs?");
    auto ident=calculate(empty), known=calculate(padded);
    require(ident[511].det==1 && ident[511].h==9, "identity control");
    require(ident[0].det==0 && ident[0].h==0, "zero control");
    require(known[271].det==-1 && known[271].h==2671, "padded winner control");
    require(known[15].det==0 && known[15].h==0, "padded singular control");
    uint64_t checked=0;
    for (std::string row : {"H??????","HCRdrs?","H~~~~~~","HCiUdiI","Hqa_YlD","H@]Xtgm"}) {
        auto graph=decode(row);
        auto all=calculate(graph);
        for (int mask=0; mask<masks; ++mask) {
            Matrix adj;
            int d=eliminate(graph,mask,adj);
            require(d==all[mask].det && (d?sum_squares(adj):0)==all[mask].h,
                    "direct modular elimination mismatch for "+row+" mask "+std::to_string(mask));
            if (d) {
                for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
                    int s=0;
                    for (int k=0;k<n;++k)
                        if (((graph[i] | (mask & (1<<i)))>>k)&1) s+=adj[k][j];
                    require(s==(i==j?d:0),"A adj(A) product mismatch");
                }
            }
            ++checked;
        }
    }
    std::cout << "PASS identity d=1 H=9; singular d=0 H=0; padded order-eight winner d=-1 H=2671\n"
              << "PASS direct elimination of "<<checked<<" masks and all nonsingular A adj(A) products\n";
}

void census(const std::string& path, int limit) {
    std::ifstream source(path,std::ios::binary);
    require(bool(source),"cannot open input");
    std::string data((std::istreambuf_iterator<char>(source)),{});
    require(!source.bad(),"input read error");
    Digest input_sha, scores_sha;
    input_sha.append(data.data(),data.size());
    auto input_hash=input_sha.finish();
    require(input_hash==pinned_input,"input SHA-256 mismatch: "+input_hash);
    require(data.size()==size_t(graph_count)*8,"input size mismatch");
    int64_t invertible=0, singular=0, max_h=0, max_den=1;
    std::vector<Winner> winners;
    Bytes bytes;
    const auto started=std::chrono::steady_clock::now();
    for (int line=1; line<=limit; ++line) {
        size_t pos=size_t(line-1)*8;
        require(data[pos+7]=='\n',"expected LF on line "+std::to_string(line));
        auto graph=decode(data.substr(pos,7));
        auto all=calculate(graph);
        for (int mask=0; mask<masks; ++mask) {
            auto r=all[mask];
            encode(bytes,mask,r);
            if (!r.det) {++singular; continue;}
            ++invertible;
            int64_t den=r.det*r.det;
            int64_t cmp=r.h*max_den-max_h*den;
            if (cmp>0) {
                max_h=r.h; max_den=den;
                winners.clear();
            }
            if (cmp>=0) winners.push_back({line,mask,r});
        }
        scores_sha.append(bytes.data(),bytes.size());
        if (line%50000==0)
            std::cerr<<"processed "<<line<<" graphs\n";
    }
    auto g=std::gcd(max_h,max_den);
    std::cout<<"input_sha256 "<<input_hash<<"\ngraphs "<<limit
             <<"\nrecords "<<invertible+singular<<"\ninvertible "<<invertible
             <<"\nsingular "<<singular<<"\nstream_bytes "<<8*(invertible+singular)
             <<"\nstream_sha256 "<<scores_sha.finish()<<"\nmaximum "<<max_h/g<<"/"<<max_den/g
             <<"\nwinning_records "<<winners.size()<<"\n";
    for (auto w:winners) std::cout<<"winner line "<<w.line<<" mask "<<w.mask<<" determinant "
                                 <<w.value.det<<" H "<<w.value.h<<"\n";
    std::cout<<"elapsed_seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<<"\n";
}
}

int main(int argc, char** argv) {
    try {
        init();
        if (argc==2 && std::string(argv[1])=="--controls") controls();
        else if (argc==2 && std::string(argv[1])=="--records") raw_records();
        else if (argc==2 || argc==3) {
            int limit=argc==3?std::stoi(argv[2]):graph_count;
            require(limit>=1 && limit<=graph_count,"invalid limit");
            census(argv[1],limit);
        } else throw std::runtime_error("usage: census --controls | census --records | census graph9.g6 [prefix_lines]");
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"FAIL "<<e.what()<<"\n"; return 1;
    }
}
