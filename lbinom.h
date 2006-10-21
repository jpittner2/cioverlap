#ifndef _lbinom_h
#define _lbinom_h
#include "la.h"
#include "basic.h"
extern unsigned long lfact(const unsigned int n);
extern unsigned long lbinom(unsigned long n, unsigned long k);
extern int ibinom(int n, int k);
extern REAL ifact(int n);
const REAL pi=3.141592653589793;
inline REAL fsqr(REAL x) {return x*x;}
extern REAL dipow(REAL x, int i);
extern REAL smartpow(REAL x, REAL y);
extern REAL gammp(REAL x, REAL y);
extern REAL mygamma(REAL x);
extern REAL ifact2(int n);
#endif
