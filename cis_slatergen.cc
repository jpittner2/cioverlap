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


void do_cis_slater(int ncore0, int nocc0, int nvirt0, int inactive_occ, int inactive_virt, bool include_occ = 1, bool number_occ = 1)
{

cout <<"core occ virt freeze disc "<<ncore0<<" "<<nocc0<<" "<<nvirt0<<" "<<inactive_occ<<" "<<inactive_virt<<endl;

int ncore = ncore0+inactive_occ;
int nocc = nocc0-inactive_occ;
int nvirt = nvirt0-inactive_virt;

cout <<"nocc_eff = "<<nocc<<endl;
cout <<"virt_eff = "<<nvirt<<endl;


slaterdet tmp(2*(nocc+(include_occ?ncore:0))); //spin restricted, closed shell fermi vacuum

int slaterfile=open("slaterfile",O_WRONLY|O_CREAT|O_LARGEFILE,0777); if(slaterfile<0) {perror("cannot open");laerror("IO error");}

if(include_occ)
    for(int iocc=1; iocc<=ncore; ++iocc) //generate fixed core occupation
        {
        tmp[2*iocc-2] = iocc; 
        tmp[2*iocc-1] = -iocc;
        }

int shiftcore = include_occ? ncore:0;
int numcore = number_occ?ncore:0;

//fermi vacuum determinant

for(int iocc=1; iocc<=nocc; ++iocc) 
	{
	tmp[2*shiftcore + 2*iocc-2] = iocc + numcore;
	tmp[2*shiftcore + 2*iocc-1] = -iocc -numcore;
	}

tmp.put(slaterfile,false);	

//order of indices will be occ,virt
//notice that we make replacement in place - parity of permutation to bring a given spinorb in front and after excitation to bring it back compensates
for(int iocc=1; iocc<=nocc; ++iocc)
	for(int ivirt=nocc+1; ivirt<=nocc+nvirt; ++ivirt)
		{
		tmp[2*shiftcore + 2*iocc-2] = ivirt + numcore;
		tmp.put(slaterfile,false); 		//alpha excitation
		tmp[2*shiftcore + 2*iocc-2] = iocc + numcore;

		tmp[2*shiftcore + 2*iocc-1] = -ivirt -numcore;
		tmp.put(slaterfile,false);	 //beta excitation
		tmp[2*shiftcore + 2*iocc-1] = -iocc - numcore;
		}

cout <<"Number of determinants generated = "<<1+2*nocc*nvirt<<endl;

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

bool include_occ=1;
bool number_occ=1;
int inactive_occ=0;
if(argc>2 && !strcmp(argv[1],"-i"))
        {
        sscanf(argv[2],"%d",&inactive_occ);
        argc -=2; argv+=2;
        }

if(argc>2 && !strcmp(argv[1],"-j"))
        {
        sscanf(argv[2],"%d",&inactive_occ);
        argc -=2; argv+=2;
	include_occ=0;
        }

if(argc>2 && !strcmp(argv[1],"-k"))
        {
        sscanf(argv[2],"%d",&inactive_occ);
        argc -=2; argv+=2;
        include_occ=0;
        number_occ=0;
        }



int inactive_virt=0;
if(argc>2 && !strcmp(argv[1],"-I"))
        {
        sscanf(argv[2],"%d",&inactive_virt);
        argc -=2; argv+=2;
        }


cout.setf(ios::fixed);
//cout.setf(ios::scientific);
    cout.precision(12);

int ncore,nocc,nvirt;
cin >>ncore >>nocc >>nvirt;

do_cis_slater(ncore,nocc,nvirt,inactive_occ,inactive_virt,include_occ,number_occ);
}


