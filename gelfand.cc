#include "nrutil_modif.h"
#include "sparsematrix.h"
#include "matexp.h"
#include "gelfand.h"
#include "traceback.h"

//implementation of class gelfpat methods

istream& operator>>(istream  &s, gelfpat &g)
{
int i,n,t,nn;
s>>n; 
if(n==0) NR::nrerror("illegal dimension of gelfand pattern");
g.resize(abs(n));

if(n<0) {nn= -n;}
else    { nn=n*(n+1)/2;} /*negative - flag to read only 1st row*/
for(i=0; i<nn; i++)
        {
	s>>t;
        g[i]= (occnum)t;
        }
g.check(n<0);
}


ostream& operator<<(ostream &s, const gelfpat &g)
{
int i,j,n;
n=g.nrows();
s << n <<'\n';
for(i=n;i>0;i--)
        {
        for(j=1;j<=n-i;j++) s << ' ';
        for(j=1;j<=i;j++) s << (int)g(j,i)  << ' ';
	s << '\n';
        }
}



void gelfpat::check(bool onlyfirstline) const /*not written efficiently*/
{
register int i,j;
if(onlyfirstline)
        {
        for(i=0;i<nn-1;i++)
                if(v[i] < v[i+1]) NR::nrerror("betweenes condition not fulfilled");
        }
else
        {
        for(j=nn; j>1;j--)
                {
                for(i=1; i<j; i++)
                        if((*this)(i,j)<(*this)(i,j-1) || (*this)(i,j-1) < (*this)(i+1,j))
                                NR::nrerror("betweenes condition not fulfilled");
                }
        }
}


//recursive generation of gelfand basis

//calculations of generator matrix elements

int main()
{
sigtraceback(SIGSEGV,1);
sigtraceback(SIGABRT,1);
sigtraceback(SIGBUS,1);
sigtraceback(SIGFPE,1);

int n;

gelfpat test;
cin >>test;
gelfpat test2;
test2=test;
test2.copyonwrite();
cout << test2;

return 0;
}
