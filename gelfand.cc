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

ostream& operator<<(ostream &s, const gelfweight &x)
        {
       int i,n;
       n=x.size();
      s << n <<'\n';
      for(i=0;i<n;i++) s << (int)x[i] << (i==n-1 ? '\n' : ' '); //endl cannot be used in the conditional expression, since it is a function
       return s;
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

int gelfpat::find(const gelfpat *kde,int hm) const /*returns -1 or index of found gelfpat, array kde must be in lexicographic order*/                 
{
register int dm,sm;
register int q;

dm = -1; hm++;
do
  {
  sm = (dm+hm)/2;
  if (!(q = ((*this)!= kde[sm]))) return(sm);
  else if (q<0) dm = sm; else hm = sm;
  }
while (hm > dm+1);
return(-1);
}


/*calculate weights of gelfand pattern (eigenvalues of diagonal generators)*/
void gelfpat::weight(gelfweight &w) const
{
if(w.size()!=nn) NR::nrerror("incompatible dimensions in gelfpat::weight");
register int n,i,j,sh,sl;

for(i=nn; i>0; i--)
        {
        if(i==nn)
                {
                sh=0;
                for(j=1;j<=i;j++) sh+= (*this)(j,i);//rely on inline and constant subexpression elimination by the compiler
                }
        else sh=sl;
        if(i==1) sl=0;
        else
                {
                sl=0;
                for(j=1; j<i; j++) sl+= (*this)(j,i-1); //rely on inline and constant subexpression elimination by the compiler
                }
        w[i-1] = sh-sl;
        }

}

#define MAXFACT 170
double ifact(const int n)
{
register int j;
static int ntop=20;
static double a[MAXFACT+1]={1.0,1.0,2.0,6.0,24.0,120.0,720.0,5040.0,
40320.0,
362880.0,
3628800.0,
39916800.0,
479001600.0,
6227020800.0,
87178291200.0,
1307674368000.0,
20922789888000.0,
355687428096000.0,
6402373705728000.0,
121645100408832000.0,
2432902008176640000.0};

if (n < 0) NR::nrerror("negative argument of factorial");
if (n > MAXFACT) NR::nrerror("overflow in factorial");
        while (ntop<n) {
                j=ntop++;
                a[ntop]=a[j]*ntop;
                }
        return a[n];
}
#undef MAXFACT


int gelfpat::irrepdim() const
{
double prod;
int i,j,n;
n=nn;
NRVec<int> p(n);

for(i=1;i<=n;i++) p[i-1]= (*this)(i,n)+n-i;
prod=1.;
for(j=n;j>=2;j--)
        {
        for(i=1;i<j;i++) prod*= (p[i-1]-p[j-1]);
        prod /= ifact(j-1);
        }

return((int)floor(prod+0.2));
}

//calculations of generator matrix elements

//recursive generation of gelfand basis
static int gelf_count;
static gelfpat gelfwork;
static gelfweight weightwork;
static gelfpat *gelfbasis;


void gelfpat_process(gelfpat &g) /*execute for each generated pattern*/
{

if(gelfbasis) gelfbasis[gelf_count] |= g; /*indexed from 0*/
gelf_count++;

cout <<"Gelfand pattern no. " <<gelf_count<<'\n';
g.check();
cout <<g;

//calculate weight
g.weight(weightwork);
cout <<weightwork;

cout <<'\n';

//calculate generators

}



/* generates gelfand patterns in lexicographical order */
void gelfgen(int i,int j)
{
occnum *var,h,l;
var= &gelfwork(i,j);
h= gelfwork(i,j+1);
l= gelfwork(i+1,j+1);
for(*var = h; *var >= l; (*var)--)
        {
        if(i<j) gelfgen(i+1,j);
        else if(j>1) gelfgen(1,j-1);
        else gelfpat_process(gelfwork);
        }
}



int gelfpat_gener(const gelfpat &g)
{
gelfwork |= g;
gelf_count=0;
weightwork.resize(g.nrows());
if(g.nrows()==1) gelfpat_process(gelfwork); else gelfgen(1,g.nrows()-1);
return gelf_count;
}




int main()
{
sigtraceback(SIGSEGV,1);
sigtraceback(SIGABRT,1);
sigtraceback(SIGBUS,1);
sigtraceback(SIGFPE,1);

gelfpat g;
cin >>g;

int idim=g.irrepdim();
cout << "Dimension of this IR: "<<idim<<"\n\n";
cout << "Lexicographicaly ordered Gelfand basis follows\n\n";

NRVec<gelfpat> basis(idim);
gelfbasis= basis; //implicit NRVec<T> -> T* conversion
int gdim=gelfpat_gener(g);
if(idim==gdim) cout <<"generation OK\n"; else cout <<"error in the generation algorithm" <<idim<<gdim<<"\n";


return 0;
}
