#include <iostream>
#include <sys/types.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <errno.h>
#include <stdio.h>

#ifdef USE_TRACEBACK
#include "traceback.h"
#endif

#include "options.h"

//LA
#include "vec.h"
#include "mat.h"
#include "smat.h"
#include "nonclass.h"
#include "qsort.h"


#include "basic.h"
#include "gelfand.h"
#include "drt.h"




int main(int argc, char **argv)
{
#ifdef USE_TRACEBACK
sigtraceback(SIGSEGV,1);
sigtraceback(SIGABRT,1);
sigtraceback(SIGBUS,1);
sigtraceback(SIGFPE,1);
#endif

int f;

cout.setf(ios::fixed);
//cout.setf(ios::scientific);
    cout.precision(12);

//sorts -u the ci vector in slater basis with repeatedly generated slater determinants (from mycipc.x)
//assumes that the same slaters are generated in the same orbital order (no canonicalization done here)
if(argc<5)  laerror("civecconsolidate civecin slaterfilein civecout slaterfileout < nelec orbnumshift");

int nelec,orbnumshift=0;

cin >>nelec>>orbnumshift ;

//read ci vector
NRMat<REAL> civec;
f=open(argv[1],O_RDONLY); if(f<0) perror("cannot open file");
civec.get(f,true);
close(f);
int ncivec=civec.nrows();
lexindex cisize=civec.ncols();

//read slaterfile
slaterbasis sl1f(cisize,nelec);
f=open(argv[2],O_RDONLY); if(f<0) perror("cannot open file");
sl1f.get(f,false);
close(f);


//reorder slater basis and ci vectors to common order
//canonicalize(sl1f,civec);

NRVec<SPMatindex> slperm1(cisize);
for(lexindex i=0; i<cisize; ++i) slperm1[i]=i;
slsort_sldetbase=&sl1f;
slsort_permbase=&slperm1[0];
slsort_nelectrons=nelec;
genqsort(0,(int)cisize-1,slsort_slbascmp,slsort_slbasswap);

//apply permutation and merge remeated entries
slaterbasis slnew(cisize,nelec);
NRMat<REAL> civecnew(0.,ncivec,cisize);
int newcisize=0;
memcpy(slnew[newcisize],sl1f[slperm1[0]],nelec*sizeof(spinorbindex));
for(int j=0; j<ncivec; ++j) civecnew(j,0)=civec(j,slperm1[0]);
lexindex i=1;
while(i<cisize)
	{
	while(i<cisize && !memcmp(slnew[newcisize],sl1f[slperm1[i]],nelec*sizeof(spinorbindex)))
		{
		for(int j=0; j<ncivec; ++j) civecnew(j,newcisize)+=civec(j,slperm1[i]);
		++i;
		}
	if(i<cisize)
		{
		++newcisize;
		memcpy(slnew[newcisize],sl1f[slperm1[i]],nelec*sizeof(spinorbindex));
		for(int j=0; j<ncivec; ++j) civecnew(j,newcisize)=civec(j,slperm1[i]);
		++i;
		}
	}
++newcisize;
	

//write result
f=open(argv[3],O_CREAT|O_TRUNC|O_WRONLY,0777);
if(write(f,&ncivec,sizeof(int))!=sizeof(int)) laerror("cannot write");
if(write(f,&newcisize,sizeof(int))!=sizeof(int)) laerror("cannot write");
for(int i=0; i<ncivec; ++i) 
	for(int j=0; j<newcisize; ++j)
		if(write(f,&civecnew(i,j),sizeof(REAL))!=sizeof(REAL)) laerror("cannot write");
close(f);

f=open(argv[4],O_CREAT|O_TRUNC|O_WRONLY,0777);
for(int j=0; j<newcisize; ++j)
	{
	if(orbnumshift)
		{
		for(int i=0; i<nelec;++i) 
			{
			int sgn=slnew(j,i)>0?1:-1;
			slnew(j,i) = sgn* (abs(slnew(j,i))-orbnumshift);
			if(abs(slnew(j,i))-orbnumshift <=0) laerror("wrong orbnumshift specified");
			}
		}
	if(write(f,slnew[j],nelec*sizeof(spinorbindex))!=nelec*sizeof(spinorbindex)) laerror("cannot write");
	}
close(f);



}


