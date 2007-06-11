#include <iostream>
#include <sys/types.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <errno.h>
#include <stdio.h>
#include "gelfand.h"
#include "drt.h"
#include "readintegrals.h"

#ifdef USE_TRACEBACK
#include "traceback.h"
#endif

#include "options.h"

//LA
#include "vec.h"
#include "mat.h"
#include "smat.h"
#include "sparsemat.h"
#include "nonclass.h"
#include "qsort.h"


void do_cis_casida(int ncore, int nocc, int nvirt)
{

NRVec<REAL> energies, orbener;

cin >>orbener;
cin >> energies; int nstate=energies.size();
NRVec<NRMat<REAL> > tddft_coefs(nstate);
for(int i=0; i<nstate-1; ++i) cin >>tddft_coefs[i];


int civec_file=open("casidawf",O_WRONLY|O_CREAT,0777); if(civec_file<0) {perror("cannot open");laerror("IO error");}

int dim[2]={nstate,1+2*nocc*nvirt};
write(civec_file,dim,2*sizeof(int));

//trivial ground state
REAL zero=0;
REAL one=1;
write(civec_file,&one,sizeof(REAL));
for(int i=0; i<2*nocc*nvirt; ++i) write(civec_file,&zero,sizeof(REAL));

//and excited states
REAL norm=1./sqrt(2.);
NRVec<NRVec<REAL> >cis_coefs(nstate-1);
NRSMat<REAL> casidaoverlaps(nstate-1);
for(int i=0; i<nstate-1; ++i)
	{
	cis_coefs[i].resize(2*nocc*nvirt);
	//casida's adjustment of the coefficients
	for(int iocc=0; iocc<nocc; ++iocc)
		for(int ivirt=0; ivirt<nvirt; ++ivirt)
			{
			cis_coefs[i][2*(iocc*nvirt+ivirt)] = 
			cis_coefs[i][2*(iocc*nvirt+ivirt)+1] = tddft_coefs[i](iocc,ivirt) * norm ; //* sqrt( (orbener[ivirt+ncore+nocc] - orbener[iocc+ncore]) / (energies[i+1] - energies[0]));
			}
	//normalize? and orthogonalize??? @@@
	cis_coefs[i].normalize();
	for(int j=0; j<=i; ++j) casidaoverlaps(i,j) = cis_coefs[i] * cis_coefs[j];
	write(civec_file,&zero,sizeof(REAL));
	cis_coefs[i].put(civec_file,false);
	}
close(civec_file);
cerr <<"overlap matrix of Casida wavefunctions " << casidaoverlaps;
}


int main(int argc, char **argv)
{
#ifdef USE_TRACEBACK
sigtraceback(SIGSEGV,1);
sigtraceback(SIGABRT,1);
sigtraceback(SIGBUS,1);
sigtraceback(SIGFPE,1);
#endif

cout.setf(ios::fixed);
//cout.setf(ios::scientific);
    cout.precision(12);

int ncore,nocc,nvirt;
cin >>ncore >>nocc >>nvirt;

do_cis_casida(ncore,nocc,nvirt);
}


