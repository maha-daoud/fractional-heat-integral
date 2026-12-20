#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Vector = std::vector<double>;
using Matrix = std::vector<Vector>;
constexpr double pi = 3.141592653589793238462643383279502884;

struct System {
    Vector r, b;
    Matrix M, A;
};

std::pair<Vector, Vector> gauss_legendre(int n) {
    Vector z(n), w(n);
    for (int i = 0; i < (n + 1) / 2; ++i) {
        double x = std::cos(pi * (i + 0.75) / (n + 0.5));
        double derivative = 0.0;
        for (int iteration = 0; iteration < 100; ++iteration) {
            double p0 = 1.0, p1 = x;
            for (int k = 2; k <= n; ++k) {
                double p2 = ((2*k-1)*x*p1 - (k-1)*p0)/k;
                p0 = p1;
                p1 = p2;
            }
            derivative = n*(x*p1-p0)/(x*x-1.0);
            double step = p1/derivative;
            x -= step;
            if (std::abs(step) < 1e-15) break;
        }
        double p0 = 1.0, p1 = x;
        for (int k = 2; k <= n; ++k) {
            double p2 = ((2*k-1)*x*p1 - (k-1)*p0)/k;
            p0 = p1;
            p1 = p2;
        }
        derivative = n*(x*p1-p0)/(x*x-1.0);
        double weight = 1.0/((1.0-x*x)*derivative*derivative);
        z[i] = (1.0-x)/2.0;
        z[n-1-i] = (1.0+x)/2.0;
        w[i] = w[n-1-i] = weight;
    }
    return {z,w};
}

double hypergeom_series(double a, double b, double c, double z) {
    double sum = 1.0, term = 1.0;
    for (int k = 1; k <= 1000; ++k) {
        term *= z*(a+k-1)*(b+k-1)/((c+k-1)*k);
        sum += term;
        if (std::abs(term) < 1e-14) return sum;
    }
    throw std::runtime_error("Hypergeometric series did not converge.");
}

double hypergeom(double a, double b, double z) {
    z = std::clamp(z, 0.0, 1.0);
    if (z <= 0.75) return hypergeom_series(a,b,1.0,z);
    double d = 1.0-a-b, t = 1.0-z;
    if (std::abs(d-std::round(d)) < 1e-12)
        throw std::runtime_error("The selected fractional order requires a different hypergeometric continuation.");
    double c1 = std::tgamma(d)/(std::tgamma(1.0-a)*std::tgamma(1.0-b));
    double c2 = std::tgamma(-d)/(std::tgamma(a)*std::tgamma(b));
    return c1*hypergeom_series(a,b,1.0-d,t)
          +c2*std::pow(t,d)*hypergeom_series(1.0-a,1.0-b,1.0+d,t);
}

template <std::size_t K>
void add_outer(Matrix& A, const std::array<int,K>& ids,
               const std::array<double,K>& d, double weight) {
    for (std::size_t i = 0; i < K; ++i)
        for (std::size_t j = 0; j < K; ++j)
            A[ids[i]][ids[j]] += weight*d[i]*d[j];
}

double angular_factor(double x, double y, double s, double C) {
    double z = (y/x)*(y/x);
    return C*4*pi*pi*x*y*std::pow(x,2*s)
          /std::pow(x+y,1+2*s)*hypergeom(-s,-s,z);
}

System assemble(int n, double s, int nq=16) {
    auto [z,w] = gauss_legendre(nq);
    Vector r(n+1), b(n+1,0.0);
    Matrix M(n+1,Vector(n+1,0.0)), A=M;
    for (int i=0;i<=n;++i) {
        double q=1.0-static_cast<double>(i)/n;
        r[i]=1.0-q*q;
    }
    double C = s<1.0 ? s*std::pow(4.0,s)*std::tgamma(1+s)/(pi*std::tgamma(1-s)) : 0.0;
    for (int i=0;i<n;++i) {
        double a=r[i], hi=r[i+1]-a;
        std::array<int,2> ids={i,i+1};
        for (int p=0;p<nq;++p) {
            double x=a+hi*z[p], weight=2*pi*hi*w[p]*x;
            std::array<double,2> phi={1-z[p],z[p]};
            add_outer(M,ids,phi,weight);
            for (int k=0;k<2;++k) b[ids[k]]+=weight*phi[k];
            if(s<1.0) {
                double ext=C*pi/s*hypergeom(1-s,-s,x*x)/std::pow(1-x*x,2*s);
                add_outer(A,ids,phi,weight*ext);
            }
        }
        if(s==1.0) {
            double v=pi*(r[i+1]*r[i+1]-a*a)/(hi*hi);
            add_outer(A,ids,std::array<double,2>{-1.0,1.0},v);
            continue;
        }
        double pwr=1/(2-2*s), val=0.0;
        for(int p=0;p<nq;++p) for(int q=0;q<nq;++q) {
            double Q=z[p],V=z[q],W=w[p]*w[q];
            double xx=a+hi*Q,d=hi*Q*std::pow(V,pwr),yy=xx-d;
            double jac=hi*hi*Q*pwr*std::pow(V,pwr-1);
            val+=W*jac*angular_factor(xx,yy,s,C)*std::pow(d,1-2*s)/(hi*hi);
        }
        add_outer(A,ids,std::array<double,2>{-1.0,1.0},val);
        for(int j=0;j<i;++j) {
            double c=r[j],hj=r[j+1]-c;
            for(int p=0;p<nq;++p) for(int q=0;q<nq;++q) {
                double Q=z[p],V=z[q],W=w[p]*w[q];
                if(j==i-1) {
                    std::array<int,3> nodes={j,i,i+1};
                    for(int t=0;t<2;++t) {
                        double X=t==0 ? Q : Q*V;
                        double Y=t==0 ? 1-Q*V : 1-Q;
                        double xx=a+hi*X, yy=c+hj*Y;
                        double d=hi*X+hj*(1-Y);
                        std::array<double,3> D={Y-1,1-X-Y,X};
                        double weight=W*hi*hj*Q*angular_factor(xx,yy,s,C)*std::pow(d,-1-2*s);
                        add_outer(A,nodes,D,weight);
                    }
                } else {
                    double xx=a+hi*Q,yy=c+hj*V,d=xx-yy;
                    std::array<int,4> nodes={j,j+1,i,i+1};
                    std::array<double,4> D={V-1,-V,1-Q,Q};
                    double weight=W*hi*hj*angular_factor(xx,yy,s,C)*std::pow(d,-1-2*s);
                    add_outer(A,nodes,D,weight);
                }
            }
        }
    }
    M.resize(n); A.resize(n); b.resize(n);
    for(auto& row:M) row.resize(n);
    for(auto& row:A) row.resize(n);
    return {r,b,M,A};
}

Matrix cholesky(const Matrix& A) {
    int n=static_cast<int>(A.size());
    Matrix L(n,Vector(n,0.0));
    for(int i=0;i<n;++i) for(int j=0;j<=i;++j) {
        double x=A[i][j];
        for(int k=0;k<j;++k) x-=L[i][k]*L[j][k];
        if(i==j) {
            if(!(x>0.0)) throw std::runtime_error("Matrix is not positive definite.");
            L[i][j]=std::sqrt(x);
        } else L[i][j]=x/L[j][j];
    }
    return L;
}

Vector solve(const Matrix& L,const Vector& b) {
    int n=static_cast<int>(b.size());
    Vector x=b;
    for(int i=0;i<n;++i) {
        for(int j=0;j<i;++j) x[i]-=L[i][j]*x[j];
        x[i]/=L[i][i];
    }
    for(int i=n-1;i>=0;--i) {
        for(int j=i+1;j<n;++j) x[i]-=L[j][i]*x[j];
        x[i]/=L[i][i];
    }
    return x;
}

Vector matvec(const Matrix& A,const Vector& x) {
    Vector y(x.size(),0.0);
    for(std::size_t i=0;i<x.size();++i)
        for(std::size_t j=0;j<x.size();++j) y[i]+=A[i][j]*x[j];
    return y;
}

double mass_norm(const Matrix& M,const Vector& x) {
    Vector y=matvec(M,x);
    double d=0.0;
    for(std::size_t i=0;i<x.size();++i) d+=x[i]*y[i];
    return std::sqrt(std::max(d,0.0));
}

int main() {
    try {
        constexpr int n=64, steps=2000;
        constexpr double dt=0.0025;
        const std::array<double,5> orders={0.2,0.4,0.6,0.8,1.0};
        std::filesystem::path out="results_cpp";
        std::filesystem::create_directories(out);
        std::ofstream validation(out/"validation.csv");
        validation<<std::setprecision(17)<<"s,u_0.05,u_0.2,u_0.5,u_1,u_5,stationary_relative_mass_norm_difference\n";
        for(double s:orders) {
            auto [r,b,M,A]=assemble(n,s);
            Matrix B=M;
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) B[i][j]+=dt*A[i][j];
            Matrix L=cholesky(B);
            Vector u(n,0.0), samples;
            std::string name=std::to_string(s).substr(0,3);
            std::ofstream profile(out/("solution_s"+name+".csv"));
            profile<<std::setprecision(17)<<"t";
            for(int i=0;i<=n;++i) profile<<",u"<<i;
            profile<<'\n';
            std::ofstream grid(out/"radial_grid.csv");
            grid<<std::setprecision(17)<<"r\n";
            for(double x:r) grid<<x<<'\n';
            for(int k=0;k<=steps;++k) {
                if(k>0) {
                    double old_center=u.front();
                    Vector rhs=matvec(M,u);
                    for(int i=0;i<n;++i) rhs[i]+=dt*b[i];
                    u=solve(L,rhs);
                    if(u.front()<old_center-1e-10) throw std::runtime_error("Center value decreased.");
                }
                for(double x:u) if(!std::isfinite(x)||x<-1e-8)
                    throw std::runtime_error("Invalid solution value.");
                if(k==20||k==80||k==200||k==400||k==2000) samples.push_back(u.front());
                profile<<k*dt;
                for(double x:u) profile<<','<<x;
                profile<<",0\n";
            }
            Vector steady=solve(cholesky(A),b),exact(n),err(n);
            double denom=std::pow(4.0,s)*std::pow(std::tgamma(1+s),2);
            std::ofstream equilibrium(out/("stationary_s"+name+".csv"));
            equilibrium<<std::setprecision(17)<<"r,finite_element,exact\n";
            for(int i=0;i<n;++i) {
                exact[i]=std::pow(1-r[i]*r[i],s)/denom;
                err[i]=steady[i]-exact[i];
                equilibrium<<r[i]<<','<<steady[i]<<','<<exact[i]<<'\n';
            }
            equilibrium<<"1,0,0\n";
            double rel=mass_norm(M,err)/mass_norm(M,exact);
            validation<<s;
            for(double x:samples) validation<<','<<x;
            validation<<','<<rel<<'\n';
            std::cout<<std::setprecision(9)<<"s="<<s<<"  u(5,0)="<<u.front()<<"  stationary difference="<<rel<<'\n';
        }
        std::cout<<"Numerical checks passed. CSV files saved to results_cpp.\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
