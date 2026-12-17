// L^4 Wilson measure. Quaternion and rejection sampler adapted from the
// project's research/analysis-orbit-2026-12-16/ape/sample.cpp.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <vector>

using std::array;
using std::vector;
struct Q {
    double a,b,c,d;
    Q operator+(Q q) const {return {a+q.a,b+q.b,c+q.c,d+q.d};}
    Q operator-(Q q) const {return {a-q.a,b-q.b,c-q.c,d-q.d};}
    Q operator*(double t) const {return {a*t,b*t,c*t,d*t};}
    Q operator*(Q q) const {
        return {a*q.a-b*q.b-c*q.c-d*q.d,a*q.b+b*q.a+c*q.d-d*q.c,
                a*q.c-b*q.d+c*q.a+d*q.b,a*q.d+b*q.c-c*q.b+d*q.a};
    }
    Q adj() const {return {a,-b,-c,-d};}
    double dot(Q q)const{return a*q.a+b*q.b+c*q.c+d*q.d;}
    double norm()const{return std::sqrt(dot(*this));}
    Q unit()const{
        double u=norm();
        if(!(u>1e-14))throw std::runtime_error("zero quaternion");
        return (*this)*(1./u);
    }
};
using Field=vector<Q>;
struct Random {
    std::mt19937_64 gen;
    std::normal_distribution<double> z{0,1};
    explicit Random(uint64_t seed):gen(seed){}
    double unif(){return (gen()>>11)*0x1p-53;}
    Q haar(){return Q{z(gen),z(gen),z(gen),z(gen)}.unit();}
    Q heat(Q n,double t) {
        if(t<1.) {
            Q q;
            do{q=haar();}while(unif()>std::exp(t*(n.dot(q)-1.)));
            return q;
        }
        for(;;) {
            double a=z(gen),b=z(gen),c=z(gen);
            double v=(a*a+b*b+c*c)/(2*t),w=unif();
            if(w*w<=1.-.5*v){
                double u=1-v,p=2*unif()-1,h=6.2831853071795864769*unif();
                double r=std::sqrt(1-u*u),s=r*std::sqrt(1-p*p);
                return n*Q{u,r*p,s*std::cos(h),s*std::sin(h)};
            }
        }
    }
};
struct Geometry {
    int L,N,M;
    array<int,4> stride;
    array<vector<int>,4> groups;
    struct Path {int a,b,c;};
    vector<array<Path,6>> paths;
    int coord(int x,int i) const {return x/stride[i]%L;}
    int shift(int x,int i,int step=1) const {
        int u=coord(x,i);
        return x+stride[i]*((u+L+step)%L-u);
    }
    int color(int x,int i) const {
        constexpr int J[4]={0,2,3,1};
        int c=J[i];
        for(int j=0;j<4;++j)if(coord(x,j)&1)c^=i^j;
        return c;
    }
    explicit Geometry(int l):L(l),N(l*l*l*l),M(4*N),stride{l*l*l,l*l,l,1},paths(M){
        for(int x=0;x<N;++x)for(int i=0;i<4;++i){
            int e=4*x+i, c=color(x,i), k=0;
            groups[c].push_back(e);
            for(int j=0;j<4;++j)if(j!=i){
                int xi=shift(x,i),xj=shift(x,j),y=shift(x,j,-1);
                int mask=(1<<c)|(1<<color(xi,j))|(1<<color(xj,i))|(1<<color(x,j));
                if(mask!=15)throw std::runtime_error("face coloring");
                paths[e][k++]={4*x+j,4*xj+i,4*xi+j};
                paths[e][k++]={4*y+j,4*y+i,4*shift(y,i)+j};
            }
        }
    }
    Q staple(const Field& u,int e)const{
        Q s{};
        for(int k=0;k<6;k+=2){
            auto p=paths[e][k],q=paths[e][k+1];
            s=s+u[p.a]*u[p.b]*u[p.c].adj()+u[q.a].adj()*u[q.b]*u[q.c];
        }
        return s;
    }
    void sweep(Field& u, Random& r,double beta) const{
        for(int pass=0;pass<3;++pass)for(auto& group:groups)for(int e:group){
            Q s=staple(u,e);
            double m=s.norm();
            if(m==0.){u[e]=r.haar();continue;}
            Q n=s*(1./m);
            u[e]=pass?(n*(2*n.dot(u[e]))-u[e]).unit():r.heat(n,m*beta);
        }
    }
};
constexpr int chains=16, warm=256, thin=4, counts=128;
constexpr double betas[]={2.299188,2.510363};
inline std::string filename(int box,int id){
    return "u"+std::to_string(box)+"-"+std::to_string(id)+".tmp";
}
