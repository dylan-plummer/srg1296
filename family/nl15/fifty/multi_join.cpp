// Reuse the campaign's exact bitset propagation. Each request pins whole rows,
// reports complete solutions, then restores the bitsets and support cache.
#define main original_single_search_main
#include "../abelian_completion_20261203/decide.cpp"
#undef main

class Census : public Search {
public:
 int found = 0, limit = 0;
 int enumerate() {
    if ((visits++ & 255) == 0 && std::chrono::steady_clock::now() > stop) return -1;
    int v = -1;
    for (int i=0; i<(int)nodes.size(); ++i)
        if (nodes[i].count>1 && (v<0 || nodes[i].count<nodes[v].count)) v=i;
    if (v<0) {
        std::cout << "S";
        for (auto &n : nodes) {
            for (size_t j=0; j<n.live.size(); ++j) if (n.live[j]) {
                std::cout << " " << 64*j+__builtin_ctzll(n.live[j]); break;
            }
        }
        std::cout << "\n"; return ++found == limit ? 1 : 0;
    }
    auto &n = nodes[v];
    for (int w=0; w<(int)n.live.size(); ++w) {
        Word bits=n.live[w];
        while (bits) {
            Word bit=bits&-bits; bits^=bit;
            auto l=log.size(), d=lost.size();
            for (int j=0;j<(int)n.live.size();++j)
                if (!clear(v,j,j==w?~bit:~Word(0))) throw std::runtime_error("invalid branch");
            int status=propagate()?enumerate():0;
            undo(l,d); if(status) return status;
        }
    }
    return 0;
 }
};
int main(int argc,char**argv) {
 if(argc!=4) return 2;
 Census s;s.load(argv[1]);s.limit=std::stoi(argv[2]);int seconds=std::stoi(argv[3]);
 for(int j=0;j<(int)s.nodes.size();++j)s.put(j);
 if(!s.propagate())throw std::runtime_error("empty model");
 int count;
 while(std::cin>>count){
    auto l=s.log.size(),d=s.lost.size();
    bool ok=true;
    for(int i=0;i<count;++i){
        int v,x;std::cin>>v>>x;
        for(int j=0;ok && j<(int)s.nodes[v].live.size();++j)
            ok=s.clear(v,j,j==x/64?~(Word(1)<<(x%64)):~Word(0));
    }
    s.stop=std::chrono::steady_clock::now()+std::chrono::seconds(seconds);
    s.found=0;s.visits=0;
    int status=(ok && s.propagate())?s.enumerate():0;
    s.undo(l,d);
    std::cout<<(status==0?"DONE":status==1?"CAP":"LIMIT")<<" "<<s.found<<" "<<s.visits<<std::endl;
 }
}
