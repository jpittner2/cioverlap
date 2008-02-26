/*
    Copyright (C) 2008 Jiri Pittner <jiri.pittner@jh-inst.cas.cz> or <jiri@pittnerovi.com>

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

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


void do_cis_casida(int ncore, int nocc, int nvirt, bool orthonormalize, bool do_casida)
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
NRMat<REAL> cis_coefs(nstate-1,2*nocc*nvirt+1);
NRSMat<REAL> casidaoverlaps(nstate-1);
for(int i=0; i<nstate-1; ++i)
	{
	//casida's adjustment of the coefficients
	for(int iocc=0; iocc<nocc; ++iocc)
		for(int ivirt=0; ivirt<nvirt; ++ivirt)
			{
			cis_coefs(i,0)=0.;
			cis_coefs(i,1+2*(iocc*nvirt+ivirt)) = 
			cis_coefs(i,1+2*(iocc*nvirt+ivirt)+1) = tddft_coefs[i](iocc,ivirt) * norm * 
					(do_casida?
				sqrt( (orbener[ivirt+ncore+nocc] - orbener[iocc+ncore]) / (energies[i+1] - energies[0]))
				:1.);
			//cout <<"casida "<<i<<" "<<iocc<<" "<<ivirt<<" "<< sqrt( (orbener[ivirt+ncore+nocc] - orbener[iocc+ncore]) / (energies[i+1] - energies[0])) <<" "<< tddft_coefs[i](iocc,ivirt)<<" "<<cis_coefs(i,1+2*(iocc*nvirt+ivirt)) <<endl;
			}
	//normalize
	if(do_casida)
	{
	REAL s=xdot(cis_coefs.ncols(),cis_coefs[i],1,cis_coefs[i],1);
	s=1./sqrt(s);
	for(int k=0; k<cis_coefs.ncols(); ++k) cis_coefs[i][k] *= s;
	}

	for(int j=0; j<=i; ++j) casidaoverlaps(i,j) = cis_coefs.row(i) * cis_coefs.row(j);
	}

cout <<"overlap matrix of Casida wavefunctions " << casidaoverlaps;

//orthonormalize
NRMat<REAL> cis_coefs_new = sqrtinv(casidaoverlaps) * cis_coefs;

cout << "check after orthonormalization" << cis_coefs_new * cis_coefs_new.transpose();

//phase alignment with previous step, are MO's aligned?
//is NOT done here, the final CI overlaps are being aligned

if(orthonormalize) cis_coefs_new.put(civec_file,false);
else cis_coefs.put(civec_file,false); 
close(civec_file);
}


int main(int argc, char **argv)
{
#ifdef USE_TRACEBACK
sigtraceback(SIGSEGV,1);
sigtraceback(SIGABRT,1);
sigtraceback(SIGBUS,1);
sigtraceback(SIGFPE,1);
#endif

bool orthonormalize=false;
bool do_casida=false;
if(argc>1 && !strcmp(*++argv,"-o")) orthonormalize=true;
if(argc>1 && !strcmp(*++argv,"-c")) do_casida=true;

cout.setf(ios::fixed);
//cout.setf(ios::scientific);
    cout.precision(12);

int ncore,nocc,nvirt;
cin >>ncore >>nocc >>nvirt;

do_cis_casida(ncore,nocc,nvirt,orthonormalize,do_casida);
}


