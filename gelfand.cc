#include "gelfand.h"
#include "traceback.h"
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

/*
NOTE: we can have projection-like wave operator and unitary-like
the projection can never be represented as exponential with FINITE argument,
as only exp(-infinity) is singular.
for truly unitary one, T will be antisymmetric, in contrast to the projection

NOTE2: nejaka souvslost s tim, ze ev. BCH rozvoj terminuje pokud jsou tam jen excitacni???

NOTE3: exp(antisymetricke) = ortogonalni, ale ne kazda ortogonalni ma realny logaritmus??? ... podtrida unimodularnich, ale my muzeme proste zmenit fazi jednoho eigenvectoru!
zajimave je, ze real a imag cast logaritmu komutuji

NOTE4 libovolnost ve fazovych faktorech musi vest na libovolnost v amplitudach, jak presne se to projevi??

NOTE: pro zachovani unitarnosti jsou deexcitacni operatory zavisle na excitacnich (antisym) a tudiz
nutne potrebujeme vyssi excitace. jedine kdyz se zbavime unitarnosti, tak je mozne vyssi excitace generovat pres deexcitacni oper.
*/

//@@@ naprogramovat detailni rozklad prostoru tenzorovych produktu podle trid ekviv orbit produktu
//@@@naprogramovat klastrovy rozvoj CI operatoru
//@@@stavove-specificka nooijenova hypoteza, opustit zcela unitarni transformace??? nebo jen pozadovat unitarni a jedno reseni H spravne, ostatni nediagonalizovat???
//@@@ otestovat numericky H-expansion metodu
//@@@napsat rutinu pro urceni vzajemne excitavanosti dvou G stavu (rozdil vah, ukazat, ze mezi 3 a vice maji E2 operatory nulove elementy, kdezto T operatory tam maji elementy obecne nenulove
//@@@ implementovat explicitne singletove a tripletove E2 operatory, vyzkouset znovu 2-elektronovy problem, zda bude presne resitelny; ukazat ze tripletove maji nulove mat. elementy v singletove G bazi a naopak, jak to bude pro viceelektronove?
//@@@@@@@@zefektivnit symtwobody
//@@@ zkusit najit numericky stabilni vypocet logaritmu matice jen s nasobenim
//@@@podivat se na exp() v gnu knihovne - chebyshev polyn?
//@@@2-el integraly neni problem nacist do pameti, problem je hamiltonian; mozna by slo i mit ulozene couplingy a jen hamiltonian delat direct
//@@@ slo by pro direct metody udelat nejakou abstr. tridu applicator, ktera by se formalne pouzivala se syntaxi applicator*vector, aby slo pouzit stejny template jako pro iterativni metody s explicitne ulozenou matici
//@@@davidson z gamess fci?, lanczos z template libr
//@@@ nacitani integralu z gamessu
//@@@direct schema - nacist integraly, aplikator H*vector postupnym nasobenim vectoru e-operatory, mezivysledek jako sparse vector, urcit nutny pocet maticovych nasobeni

//@@@@@@ slo by najit T takove, ze by dalo spravne jen jeden eigenvalue-vector H??? (a melo ridkou matici v G bazi)
//@@@@@@ udelat jiny maly priklad, bez symetri a dim(CI) > number of integrals

//implementation of class gelfpat methods

istream& operator>>(istream  &s, gelfpat &g)
{
int i,n,t,nn;
s>>n; 
if(n==0) laerror("illegal dimension of gelfand pattern");
g.resize(abs(n));

if(n<0) {nn= -n;}
else    { nn=n*(n+1)/2;} /*negative - flag to read only 1st row*/
for(i=0; i<nn; i++)
        {
	s>>t;
        g[i]= (occnum)t;
        }
g.check(n<0);
return s;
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
return s;
}

ostream& operator<<(ostream &s, const gelfweight &x)
        {
       int i,n;
       n=x.size();
      s << n <<'\n';
      for(i=1;i<=n;i++) s << (int)x[i] << (i==n ? '\n' : ' '); //endl cannot be used in the conditional expression, since it is a function
       return s;
       }




void gelfpat::check(bool onlyfirstline) const /*not written efficiently*/
{
register int i,j;
if(onlyfirstline)
        {
        for(i=0;i<nn-1;i++)
                if(v[i] < v[i+1]) laerror("betweenes condition not fulfilled");
        }
else
        {
        for(j=nn; j>1;j--)
                {
                for(i=1; i<j; i++)
                        if((*this)(i,j)<(*this)(i,j-1) || (*this)(i,j-1) < (*this)(i+1,j))
                                laerror("betweenes condition not fulfilled");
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
if(w.size()!=nn) laerror("incompatible dimensions in gelfpat::weight");
register int i,j,sh,sl=0;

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
        w[i] = sh-sl;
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

if (n < 0) laerror("negative argument of factorial");
if (n > MAXFACT) laerror("overflow in factorial");
        while (ntop<n) {
                j=ntop++;
                a[ntop]=a[j]*ntop;
                }
        return a[n];
}
#undef MAXFACT


/*hammermesh eq 10-25, highest weight == generalized partition of r into n parts*/
int UNirrepdim(const Partition x)
{
double prod;
int i,j,n;
Partition p(n=x.size());
for(i=1;i<=n;i++) p[i-1]= x[i-1]+n-i;

prod=1.;
for(j=p.size();j>=2;j--)
        {
        for(i=1;i<j;i++) prod*= (p[i-1]-p[j-1]);
        prod /= ifact(j-1);
        }

return((int)floor(prod+0.2));
}

const Partition Partition::adjoint() const
{
Partition q(0,nn);
  int i,j;

  for (i=0;i<nn;i++) {
    for(j=0; j<nn&&v[j]>i; ++j);
    q[i]=j;
  }
return q;
}

//matsen-pauncz hook length formula
int SRirrepdim(const Partition p)
{
  int r_tabenum;
  int i,j;
  double prod;
  Partition pp;
  if((i=p.sum())<=p.size()) pp=p;
  else
	{
	pp.resize(i);
	for(j=0;j<p.size();++j) pp[j]=p[j];
	for(;j<i;++j) pp[j]=0;
	}
  Partition q=pp.adjoint();

  prod=1.0;
  for (i=1;i<=q[0];i++)
    for (j=1;j<=p[i-1];j++) prod*=((double)p[i-1]-j+q[j-1]-i+1);
  r_tabenum=(int) floor(ifact(p.sum())/prod+.2);
  return r_tabenum;
}

//calculations of elementary and non-elementary generator matrix elements
void calcelemgen(Ugenerators &E,int i, NRVec<gelfpat> &gelfbasis,int ket,gelfpat &gwork)
/*gwork is a current working pattern - copy of basis[ket], to avoid local malloc call, must be modified and at the end reset to its original shape */
{
/*Use the fact that basis is being generated in lexicographical order
and hence the possible bra numbers are < ket number and they have been
generated already. Possible bra means here having nonzero matrix element.
Also we search in a lexicographically sorted array of gelfand patterns
and hence we can search by bisection or even perhaps better. Bisection
is implemented here.
Cf. equation 13.50 in Spin eigenfunctions by  Pauncz for more details.*/

int bra;
register int j;
register occnum *ptr;

if(i>=gwork.nrows()) laerror("i in calcelemgen must be smaller than n");


/*increment all elements in i-th line*/
for(j=1;j<=i;j++)
	{
	ptr= &gwork(j,i);
	/*if result is legal gelfpat calc. matrix element*/
	if(*ptr < gwork(j,i+1) && (i==1 || j==1 || *ptr < gwork(j-1,i-1)) )
		{
		register int k,d,dprime,ii;
		register double prod,denom;
		register occnum *Gbase;

		(*ptr)++;
		bra=gwork.find(gelfbasis,ket-1); /*ket-1: bra must be different from ket*/		
		(*ptr)--; /*put working gelfpat into original shape*/
		if(bra<0) laerror("algorithm error - bra not yet in basis");

		/*calculate matrix element wrto this bra vector*/
		/*Gelem avoided and pointers used instead for more efficiency*/
		denom=prod=1.0;
		d= *ptr +i-j;
		dprime=d+1;
		ii=i+1;
		Gbase= &gwork(1,ii)-1;
		for(k=1; k<=ii; k++) prod*= (Gbase[k]+ii-k-dprime);
		if(i>1)
			{
			ii=i-1;
                	Gbase= &gwork(1,ii)-1;
			for(k=1; k<=ii; k++) prod*= (Gbase[k]+ii-k-d);
			}
		Gbase= &gwork(1,i)-1;
		for(k=1; k<=i; k++) if(k!=j) {register int p; p=Gbase[k]+i-k; denom*= ((p-d)*(p-dprime)); }
		prod=sqrt(fabs(prod/denom));

		/*save the matrix element*/
		if(prod) E(i,i+1).add(bra,ket,(REAL)prod);
		}
	}
}


//calculate the matrix elements of remaining generators (1-particle CI coupling coefficients)
void calcothergen(Ugenerators &E,const int n)
{
/*calculate other raising generators from commutation rules 13.47 in Spin eigenf.*/
/*diagonal and elementary raising ones must have been done already*/
int i,j;
for(i=1; i<=n-2;i++)
    for(j=i+1; j<n; j++)
	E(i,j+1)= commutator(E(i,j),E(j,j+1)); /*recurrent formula, order in j loop crucial*/
}


//calculate 2-particle CI coupling coefficients
SparseMat<REAL> twobodyop(const Ugenerators &E, const int r,const int s,const int t,const int u,const bool onlyhalf,const bool normal)
{
int idim=E(1,1).nrows();
SparseMat<REAL> m(idim,idim);

if(s==t && normal) 
	{
	if(onlyhalf)
		{
		if(r<=u) m-=E(r,u);
		}
	else m.axpy(-1.,E(r,u),E.transp(r,u));
	}
if(onlyhalf) m.setsymmetric();//let gemm calculate only a half
m.gemm(1.,E(r,s),E.transp(r,s)?'t':'n',E(t,u),E.transp(t,u)?'t':'n',1.);
if(onlyhalf) m.defineunsymmetric();

return m;
}

//and a symmetrized version thereof which can be contracted with a non-redundant list of 2-electron integrals
//this routine is a major bottleneck in the calculation, is rather naive now
SparseMat<REAL> symtwobodyop(const Ugenerators &E, const int r,const int s,const int t,const int u,const bool onlyhalf,const bool normal)
{
SparseMat<REAL> m;

//@@@@@@@here can be saved also, something like if(r==s?.5:1)*if(t==u?.5:1)(Ers+Esr)*(Etu+Eut), symetrizovane E predpocitat, one-body parts treat extra
m=twobodyop(E,r,s,t,u,onlyhalf,normal);
if(r!=s) m+=twobodyop(E,s,r,t,u,onlyhalf,normal);
if(t!=u) m+=twobodyop(E,r,s,u,t,onlyhalf,normal);
if(r!=s && t!=u) m+=twobodyop(E,s,r,u,t,onlyhalf,normal);

if(!(r==t && s==u))
    	{
	if(r!=t&&r!=u&&s!=t&&s!=u) 
		{
		//in this case the two E's commute 
		m*=2.;
		}
	else
   		{
		m+=twobodyop(E,t,u,r,s,onlyhalf,normal);
       		if(r!=s) m+=twobodyop(E,t,u,s,r,onlyhalf,normal);
       		if(t!=u) m+=twobodyop(E,u,t,r,s,onlyhalf,normal);
       		if(r!=s && t!=u) m+=twobodyop(E,u,t,s,r,onlyhalf,normal);
		}
	}
if(onlyhalf) m.setsymmetric();
m.simplify();
return m;
}


SparseMat<REAL> antisymtwobodyop(const Ugenerators &E, const int p, const int q, const int r,const int s, const bool onlyhalf,const bool normal)
{
SparseMat<REAL> m;
m=twobodyop(E,p,q,r,s,onlyhalf,normal);
m-=twobodyop(E,s,r,q,p,onlyhalf,normal);
m.simplify();
return m;
}

SparseMat<REAL> antisymonebodyop(const Ugenerators &E, const int p, const int q, const bool onlyhalf)
{
int idim=E(p,q).nrows();
SparseMat<REAL> m(idim,idim);
if(onlyhalf)
	{
	if(E.transp(p,q)) {m -=E(p,q);}
	else	{m=E(p,q);}
	}
else
	{
	if(E.transp(p,q)) {m=E(p,q).transpose() - E(p,q);}
	else {m=E(p,q)-E(p,q).transpose();}
	}
return m;
}

//generate all antisymmetrized one-body operators
//for simplicity, store it as fourindex with latter two indices=0
fourindex<index4type, SparseMat<REAL> > allantisymonebodyop(const Ugenerators &E, const bool onlyhalf)
{
int n=E.nrows();
fourindex<index4type, SparseMat<REAL> > result(n);
for(int i=1; i<=n; ++i)
    for(int j=i+1; j<=n; ++j)
	result.add(i,j,0,0,antisymonebodyop(E,i,j,onlyhalf));
return result;
}

//generate all antisymmetrized two-body operators
fourindex<index4type, SparseMat<REAL> > allantisymtwobodyop(const Ugenerators &E, const bool onlyhalf, const bool normal)
{
int n=E.nrows();
fourindex<index4type, SparseMat<REAL> > result(n);
result.setsymmetry(twobodyantisym);
for(int i=1; i<=n; ++i)
    for(int j=i+1; j<=n; ++j)
	{
	result.add(i,j,i,j,antisymtwobodyop(E,i,j,i,j,onlyhalf,normal));
	result.add(i,j,j,j,antisymtwobodyop(E,i,j,j,j,onlyhalf,normal));
	result.add(j,i,i,i,antisymtwobodyop(E,j,i,i,i,onlyhalf,normal));
	for(int k=1; k<=n; ++k)	
		if(k!=i && k!=j)
			{
			result.add(i,k,j,k,antisymtwobodyop(E,i,k,j,k,onlyhalf,normal));
			result.add(i,j,k,k,antisymtwobodyop(E,i,j,k,k,onlyhalf,normal));
			result.add(i,k,k,j,antisymtwobodyop(E,i,k,k,j,onlyhalf,normal));
			}
	for(int k=j+1; k<=n;++k)
		for(int l=k+1; l<=n;++l)
			{
			result.add(i,k,j,l,antisymtwobodyop(E,i,k,j,l,onlyhalf,normal));
			result.add(i,l,j,k,antisymtwobodyop(E,i,l,j,k,onlyhalf,normal));
			result.add(i,j,k,l,antisymtwobodyop(E,i,j,k,l,onlyhalf,normal));
			result.add(i,l,k,j,antisymtwobodyop(E,i,l,k,j,onlyhalf,normal));
			result.add(i,k,l,j,antisymtwobodyop(E,i,k,l,j,onlyhalf,normal));
			result.add(i,j,l,k,antisymtwobodyop(E,i,j,l,k,onlyhalf,normal));
			}
	}

return result;
}

////////////////////////////////////////////////////////////////////////////////
//recursive generation of gelfand basis
static int gelf_count;
static gelfpat gelfwork;
static gelfweight weightwork;
static NRVec<gelfpat> gelfbasis;
static Ugenerators E;


void gelfpat_process(gelfpat &g) /*execute for each generated pattern*/
{

if(gelfbasis) gelfbasis[gelf_count] |= g; /*indexed from 0*/

// g.check(); //debug

//calculate weight
g.weight(weightwork);

/*add contributions to diagonal generators; their matrices indexed from 1*/
        for(int i=1; i<=g.nrows(); i++) if(weightwork[i]) E(i,i).add(gelf_count,gelf_count,weightwork[i]);
        /*calculate matrices of elementar raising generators E_i,i+1*/
        for(int i=1; i< g.nrows(); i++) calcelemgen(E,i,gelfbasis,gelf_count,g);

gelf_count++;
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
int n=g.nrows();
int idim=UNirrepdim(g);
gelfbasis.resize(idim);
E.resize(n); for(int i=0; i<n*(n+1)/2; i++) E[i].resize(idim,idim);
if(g.nrows()==1) gelfpat_process(gelfwork); else gelfgen(1,g.nrows()-1);
calcothergen(E,g.nrows());
return gelf_count;
}


//auxiliary routine to adjust eigenvectors to guarantee real logarithm
//at the moment not rigorous yet
void adjustphases(NRMat<double> &v)
{
int n=v.nrows();
double det=determinant(v);
int nchange=0;
for(int i=0; i<n;++i) if(v[i][i]<0.)
        {
        cblas_dscal(n,-1.,v[i],1);
        nchange++;
        }
if(det<0) nchange++;
if(nchange&1)//still adjust to get determinant=1
        {
        int imin=-1; double min=1e200;
        for(int i=0; i<n;++i)
                if(abs(v[i][i])<min)
                        {
                        imin=i;
                        min=abs(v[i][i]);
                        }
        cblas_dscal(n,-1.,v[imin],1);
        }
}


//read integrals from the aces2 interface and optionally build up the hamiltonian
//NOTE: the user must force ACES2 to output h, not fock, by means of removing all active electrons using GUESS file
int readintegrals(OneElInt &onelint, fourindex<index4type,REAL> *twoelint, SparseMat<REAL> *h, const Ugenerators &E, REAL &ecore, bool incl2el=1)
{
int nbas;
unsigned long recl;

int f1=open("ftn33",O_RDONLY); if(f1<0) laerror("cannot open ftn33");
read(f1,&recl,sizeof(unsigned long));
nbas=recl/sizeof(double);
lseek(f1,0,SEEK_SET);
onelint.resize(nbas);
NRVec<double> buf(nbas);
for(int i=0; i<nbas;++i)
	{
	read(f1,&recl,sizeof(unsigned long));
	read(f1,buf,nbas*sizeof(double));
	for(int j=0; j<nbas;++j) onelint(i+1,j+1)=buf[j];
	read(f1,&recl,sizeof(unsigned long));
	}
close(f1);

if(h)
	{
	for(int i=1; i<=nbas;++i)
		for(int j=i;j<=nbas;++j)
			h->axpy(onelint(i,j),E(i,j));
	h->setsymmetric();
	h->simplify();
	}

//now two-electron beasts
const int blocksize=1024;
double value[blocksize];
packedindex acesindex[blocksize];
unsigned int npacked;

int f2=open("ftn03",O_RDONLY); if(f2<0) laerror("cannot open ftn03");
if(twoelint) twoelint->resize(nbas);
int jj=0;
cout <<"two-electron integrals\n";
do{
read(f2,&recl,sizeof(recl));
if(recl!=sizeof(value)+sizeof(acesindex)+sizeof(npacked)) laerror("wrong record size in ftn03");
read(f2,&value,sizeof(value));
read(f2,&acesindex,sizeof(acesindex));
read(f2,&npacked,sizeof(npacked));
read(f2,&recl,sizeof(recl));
if(npacked) //process the integrals
	{
	for(unsigned int ii=0;ii<npacked; ++ii)
		{
		cout <<++jj<<" : "<<(int)acesindex[ii][0]<<' '<<(int)acesindex[ii][1]<<' ' <<(int)acesindex[ii][2]<<' '<<(int)acesindex[ii][3] <<" : " <<value[ii] <<endl;
		//for (pq|rs) the indices are s,r,q,p on little endian or p,q,r,s on big endian, both are OK within permutation symmetry
		if(twoelint) twoelint->add(acesindex[ii],value[ii]);
		if(h && incl2el) 
			{
			h->axpy(.5*value[ii],symtwobodyop(E,acesindex[ii][0],acesindex[ii][1],acesindex[ii][2],acesindex[ii][3]));
			if((jj%32)==0) h->simplify(); //otherwise it grows terribly
			cout << "size: "<<h->length()<<endl;
			}
		}
	}
} while(npacked);

if(twoelint) twoelint->setsymmetry(twoelectronreal);

if(h && incl2el) h->simplify();

read(f2,&recl,sizeof(recl));
read(f2,&buf[0],nbas*sizeof(double));
read(f2,&recl,sizeof(recl));

double energies[3];
read(f2,&recl,sizeof(recl));
read(f2,&energies,sizeof(energies));
read(f2,&recl,sizeof(recl));

cout << "Core energy read "<<energies[2]<<endl;
cout << "number of itegrals read "<<jj<<endl;
ecore=energies[2];

close(f2);

//tests with one-electron integrals
cout <<"one-electron integrals\n"<<onelint;
if(!incl2el)
{
NRSMat<REAL> h1(onelint);
NRSMat<REAL> h1bak(onelint);
NRMat<REAL> v1(nbas,nbas);
NRVec<REAL> e1(nbas);
diagonalize(h1,e1,&v1,0);
adjustphases(v1);
cout <<"diagonalized one-electron integrals\n";
cout <<e1+energies[2];
cout <<v1;
NRMat<REAL> t1= -log(v1);
cout <<"one-electron amplitudes\n"<<t1;
cerr <<"error of one-particle exp and diagonalization "<<(exp(-t1)*h1bak*exp(t1)-diagonalmatrix(e1)).norm()<<endl;
}

return nbas;
}


// for generation of partitions
static int partitioncount;
static int partitiontyp;
static int partitiontypabs;
static Partition partit;
static void (*partitionprocess) (int,Partition &);

static int checksum;
void partprocess(int n,Partition &p)
{
cout <<"Partition: " <<p;
int srd, und;
srd=SRirrepdim(p);
und=UNirrepdim(p);
cout <<" Sr dim "<<srd<<" Un dim "<<und<<endl;
checksum+=srd*und;
}

void partgen(int remain,int pos)
{
int hi,lo;
if(remain==0) {++partitioncount; partitionprocess(pos,partit); return;}
if(partitiontyp) lo=(remain+partitiontypabs-pos-1)/(partitiontypabs-pos); else lo=1;
hi=remain;
if(partitiontyp>0) hi -= partitiontypabs-pos-1;
if(pos>0 && partit[pos-1] < hi) hi= partit[pos-1];
for(partit[pos]=hi; partit[pos]>=lo; --partit[pos]) partgen(remain-partit[pos],pos+1);
partit[pos]=0;
}

int partgener(int size,int n,int typ,void (*process) (int,Partition &))
{
if(size<0||n<0) laerror("invalid n for partgener");
if(n==0) return 0;
if(typ>0 && n<typ) return 0;
partitioncount=0;
partitiontyp=typ;
partitiontypabs=typ>=0?typ:-typ;
partitionprocess=process;
if(typ<0 && -typ>n) typ=-n;
if(size<( typ==0?n:(typ>0?typ:-typ))) laerror("partgener: insufficient size");
partit.resize(size);
for(int i=0; i<size;++i) partit[i]=0;
partgen(n,0);
return partitioncount;
}

int ipow(int x, int i)
{
int y=1;
if(x==0)
        {
        if(i>0) return(0);
        laerror("zero base and nonpositive exponent of a power");
        }
if(i) {
        if(i<0) laerror("negative exponent in ipow");
        do
                {
                if(i&1) y *= x;
                x *= x;
                }
        while((i >>= 1)/*!=0*/);
        }
return(y);
}




int main(int argc, char **argv)
{
sigtraceback(SIGSEGV,1);
sigtraceback(SIGABRT,1);
sigtraceback(SIGBUS,1);
sigtraceback(SIGFPE,1);

cout.setf(ios::fixed);
    cout.precision(12);

const bool onebodyonly=0; //INCLUDE ALSO TWO-BODY INTERACTIONS
int nspace,Npart;

if(argc == 3) 
	{//@@@predelat na sstream
	sscanf(argv[1],"%d",&nspace);
	sscanf(argv[2],"%d",&Npart);
	cout <<"Tensor space "<<nspace<<" "<<Npart<<endl;
	checksum=0;
	partgener(nspace,Npart,-nspace,partprocess);
	cout <<"Total dimension "<<checksum;
	cout <<" should be " << (Npart>0?ipow(nspace,Npart):0) <<endl;
	exit(0);
	}

gelfpat g;
cout << "input gelfand pattern\n";
cin >>g;

int idim=UNirrepdim(g);
int n=g.nrows();

cout << "U("<<g.orbnum()<<") irrep dimension is "<<idim<<endl;
cout << "S("<<g.partnum()<<") irrep dimension is "<<SRirrepdim(g)<<endl;




//create the basis and representation matrices of the generaters
int gdim=gelfpat_gener(g);
if(idim==gdim) cout <<"generation OK, basis size = "<<idim<<"\n"; else cout <<"error in the generation algorithm" <<idim<<gdim<<"\n";


//print basis 
#if 1
cout << "Lexicographicaly ordered Gelfand basis\n\n";
for(int i=0;i<idim;++i) 
	{
	cout <<"Gelfand pattern no. ";
	cout <<i;
	cout<<"\n";
	cout <<gelfbasis[i];
	cout <<"\n";
	}
#endif

#if 1
//print generators
for(int i=1;i<=g.nrows();++i) 
    for(int j=1; j<=i;++j)
	cout << "Generator E("<<j<<','<<i<<")\n"<<E(j,i);
#endif

#if 0
for(int i=1;i<=g.nrows();++i)
    for(int j=1; j<=i;++j)
        cout << "Length of Generator E("<<j<<','<<i<<")\n"<<E(j,i).length() <<'\n';
#endif

#if 0
for(int i=1;i<=g.nrows();++i)
    for(int j=1; j<i;++j)
	{
	//for i!=j exp(E) should be just 1+E+E^2/2 since e^3 is 0 for electrons
	SparseMat<REAL> test=exp(E(j,i)) -1. -E(j,i) -E(j,i)*E(j,i)*0.5;
	cout  << " test "<<j<<','<<i<< ": "<<test.norm()<<'\n';
	}
#endif

#if 0
{
int r,s,t,u;
for(r=1; r<=n; r++) for(s=1; s<=n; s++)
        for(t=1; t<=n; t++) for(u=1; u<=n; u++)
           {
		cout << "Two-body operator " <<r<<s<<t<<u<<": "<<twobodyop(E,r,s,t,u,0);
	   }
}
#endif

#if 0
{
int r,s,t,u;
for(r=1; r<=n; r++) for(s=1; s<=n; s++)
        for(t=1; t<=n; t++) for(u=1; u<=n; u++)
	   if(r!=t&&r!=u&&s!=t&&s!=u)
           {
		//verify that such commutators vanish
                cout << "commutator of " <<r<<s<<" and "<<t<<u<<": " << Ecommutator(E,r,s,t,u).norm() <<endl;
           }
}
#endif

#if 0
{
//this is a memory killer - explicitly store all two-body Ci couplings
int r,s,t,u;
fourindex<unsigned char,SparseMat<double> > CIcoupling2(n);
for(r=1; r<=n; r++) for(s=1; s<=r; s++)
        for(t=1; t<=r; t++)
           {
           int h=t;
           if(t==r && s<t) h=s;  /*ensure rs>=tu if r==t*/
           for(u=1; u<=h; u++)
                {
		   CIcoupling2.add(r,s,t,u,symtwobodyop(E,r,s,t,u));
		}
	   }
cout <<"Symmetric Two-body operator \n";
cout <<CIcoupling2;
}
#endif

OneElInt onelint;
SparseMat<REAL> hamilt(idim,idim);
REAL ecore;
int nbas2=readintegrals(onelint, NULL, &hamilt, E, ecore,!onebodyonly);
if(nbas2!=n) laerror("inconsistent integral file");
cout <<"Hamiltonian\n"<<hamilt;

NRSMat<REAL> hdense(hamilt);
NRVec<REAL> w(idim);

//diagonalize the FCI hamiltonian and compute T operator as a matrix logarithm of its eigenvectors (adjust sign to have a real-valued ones)
cout <<"test hamilt\n"<<hdense;
NRMat<REAL> v(hamilt); diagonalize(v,w,1,0);adjustphases(v);
w+=ecore;
cout <<"eigenvalues\n"<<w;
cout <<"eigenvectors "<<v.getcount()<<"\n"<<v;
NRMat<REAL> T= -log(v);
cout <<"T operator\n"<<T;
NRMat<REAL> eT=exp(T);
cout <<"exp of T operator\n"<<eT;
cerr << "test accuracy of T operator "<< (v.transpose()-eT).norm()<<endl;
cerr << "test antisymmetry of T operator "<< (T+T.transpose()).norm()<<endl;
double Tnorm=T.norm();
cerr << "norm of T operator "<<Tnorm<<endl;

NRMat<REAL> h(hamilt);
NRMat<REAL> hdiag=exp(-T)*h*exp(T) + ecore;
cerr <<"error exp and diagonalization = "<<(hdiag - diagonalmatrix(w)).norm()<<endl;

NRMat<REAL> hdiag2=BCHexpansion(h,T,40) + ecore;
cerr <<"error of BCH expansion = "<<(hdiag2 - diagonalmatrix(w)).norm()<<endl;

//now test whether BCH terminates when only excitation or only deexcitations operators are included in t
//now simply treat partially occupied as occupied ones
int nfermi=0;
NRMat<REAL> hnormal=h-h[nfermi][nfermi];
gelfweight fermiweight(n);
gelfbasis[nfermi].weight(fermiweight);
cerr <<"weight of fermi vacuum \n"<<fermiweight;
int nocc=0;
for(int i=1; i<=n; ++i) if(gelfbasis[nfermi](i,n)) ++nocc;
cerr << "number of occupied orbitals = "<<nocc<<endl;

//generate arbitrary monoexcitations
SparseMat<REAL> ttrialsparse(idim,idim);
for(int i=1; i<=n;++i) if(fermiweight[i] >0)
	{
	for(int a=1; a<=n;++a) if(fermiweight[a]==0)
		ttrialsparse += (E.transp(i,a)?E(i,a).transpose():E(i,a)) * (random()/(1.+RAND_MAX));
	}
cerr <<"test BCH one-body\n";
NRMat<REAL> ttrial(ttrialsparse); 
BCHexpansion(hnormal,ttrial,20);

#if 0
//precompute representations of all twobody operators
fourindex<index4type,SparseMat<REAL> > E2(n);
for(int i=1; i<=n; ++i) for(int j=1; j<=n; ++j)
	for(int k=1; k<=n; ++k) for(int l=1; l<=n; ++l)
		E2.add(i,j,k,l,twobodyop(E, i,j,k,l,0,1));

cout <<"two body operators\n" <<E2;

//generate also arbitrary biexcitations into the trial t 
fourindex<index4type,SparseMat<REAL> >::iterator it,end=E2.end();
for(it=E2.begin(); it!=end; ++it)
	{
	if(fermiweight[it->index.indiv.i]>0 && fermiweight[it->index.indiv.j] ==0
		&& fermiweight[it->index.indiv.k]>0  && fermiweight[it->index.indiv.l]==0 )
		ttrialsparse += it->elem * (random()/(1.+RAND_MAX));
	}


cerr <<"test BCH two-body\n";
NRMat<REAL> ttrial2(ttrialsparse);
cout <<"test trial twobody excitation operator\n"<<ttrial2;
BCHexpansion(hnormal,ttrial2,20);
#endif


//now try to expand the exact t operator as a least squares fit into ANTISYMMETRIC one- and two- body terms and find the one- and two-body amplitudes
fourindex<index4type,SparseMat<REAL> > allcouplings(n);
if(!onebodyonly) allcouplings=allantisymtwobodyop(E,1,1);
allcouplings+=allantisymonebodyop(E,1);
cout <<"all antisymmetric coupling operators\n"<<allcouplings;
int nvar=allcouplings.length();
cerr <<"# of antisymmetric coupling operators = "<<nvar<<endl;
cerr <<"# of independent T operator elements = "<<idim*(idim-1)/2<<endl;

//now construct the normal equations for the fit and try to solve them
//note indices in gelfand basis run from 0 to idim-1
fourindex<index4type,SparseMat<REAL> >::iterator alpha,beta;

//rhs. by a matrix x supervector product
NRMat<REAL> t(1,nvar);
beta=allcouplings.begin();
for(int i=0; i<nvar;++i,++beta)
		t[0][i]= beta->elem.dot(T);

//matrix of the normal equations, matrix.matrix product with a contraction 
//over  the  supervector index IJ of lower triangle of antisymmetric sparse matrices
NRSMat<REAL> A(nvar);
beta=allcouplings.begin();
for(int i=0; i<nvar;++i,++beta)
	{
	alpha=allcouplings.begin();
	for(int j=0; j<=i;++j,++alpha)
		A(i,j) = beta->elem.dot(alpha->elem);
	}

cout <<"fit matrix \n"<<A;
cout <<"fit rhs\n"<<t;

NRMat<REAL> B(A);
NRVec<REAL> W(nvar);
NRMat<REAL> V(nvar,nvar);
singular_decomposition(B,NULL,W,&V,0);
cout <<"singular values of the fit matrix\n"<<W;
int snonzero=0;
for(int i=0; i<nvar; ++i) if(W[i]>SPARSEEPSILON) ++snonzero;
cerr <<"# of nonzero singular values = "<<snonzero<<endl;
cout <<"singular vectors of the fit matrix (rows)\n"<<V;

double det;
linear_solve(A,&t,&det);

cerr <<"determinant of the normal equation is "<<det<<endl;
cout <<"amplitudes\n";
alpha=allcouplings.begin();
NRMat<REAL> Tnew(0.,idim,idim); //immediatelly also reconstruct the new T operator
for(int i=0; i<nvar;++i,++alpha)
    if(abs(t[0][i])>SPARSEEPSILON)
	{
	cout << (int) alpha->index.indiv.i<<' ' << (int) alpha->index.indiv.j<<' '<< (int) alpha->index.indiv.k<<' '<< (int) alpha->index.indiv.l<<" : " << t[0][i]<<endl;
	Tnew += alpha->elem * t[0][i] ; //dense +=sparse*scalar, make later axpy
	}
Tnew -= Tnew.transpose(); //we computed just onlyhalf //this construct is not efficient
cout << "reconstructed T operator\n"<<Tnew;

//verify whether the fit yields an exact solution
cerr << "difference between ordinary and fitted T operator = "<< (T-Tnew).norm()<<endl;

//use the new T operator to transform the hamiltonian all the way back for a foolproof verification
NRMat<REAL> hdiag3=exp(-Tnew)*h*exp(Tnew) + ecore;
cerr <<"FINAL ERROR of fit and exp and diagonalization = "<<(hdiag3 - diagonalmatrix(w)).norm()<<endl;


return 0;
}
