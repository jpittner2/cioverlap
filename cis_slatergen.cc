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


void do_cis_slater(int nocc, int nvirt)
{

slaterdet tmp(2*nocc); //spin restricted, closed shell fermi vacuum

int slaterfile=open("slaterfile",O_WRONLY|O_CREAT,0777); if(slaterfile<0) {perror("cannot open");laerror("IO error");}


for(int iocc=1; iocc<=nocc; ++iocc) 
	{
	tmp[2*iocc-2] = iocc;
	tmp[2*iocc-1] = -iocc;
	}
tmp.put(slaterfile,false);	

//order of indices will occ,virt
for(int iocc=1; iocc<=nocc; ++iocc)
	for(int ivirt=nocc+1; ivirt<=nocc+nvirt; ++ivirt)
		{
		tmp[2*iocc-2] = ivirt;
		tmp.put(slaterfile,false);
		tmp[2*iocc-2] = iocc;

		tmp[2*iocc-1] = -ivirt;
		tmp.put(slaterfile,false);	
		tmp[2*iocc-1] = -iocc;
		}

close(slaterfile);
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

int nocc,nvirt;
cin >>nocc >>nvirt;

do_cis_slater(nocc,nvirt);
}


