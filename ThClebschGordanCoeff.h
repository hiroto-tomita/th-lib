#ifndef THCLEBSCHGORDANCOEFF_H
#define THCLEBSCHGORDANCOEFF_H


class ThClebshGordanCoeff{
protected:
    long double Combination(long n, long r){
        long p1 = r+1;
        long p2 = n-r;
        long double v1 = 1.0L;
        long double v2 = 1.0L;
        for(long i=p1; i<=n; i++){ v1 *= i; }
        for(long i=2; i<=p2; i++){ v2 *= i; }
        long double rs = v1 / v2;
        return rs;
    }

public:











};


#endif // THCLEBSCHGORDANCOEFF_H
