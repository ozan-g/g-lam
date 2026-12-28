#define VNS glam
#include VER
#include <vector>
#include <cstdint>
extern "C" double NAME(const double*r1,const double*r2,const double*t,int64_t n,double*o,int M,int loop){static std::vector<VNS::Status> s;s.resize(n);VNS::Options q;q.revolutions=M;
 if(loop){for(int64_t i=0;i<n;++i)VNS::solve(r1+3*i,r2+3*i,t[i],1.0,q,o+3*i,o+3*n+3*i);}else VNS::solve_batch(n,r1,r2,t,1.0,q,o,o+3*n,s.data(),1);return o[0];}
