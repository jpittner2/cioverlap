#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <errno.h>
#include <stdio.h>
#define EPSPRINT .05

#include "la.h"
#include "fourindex.h"
#include "nonclass.h"
#include "basic.h"

#ifdef USE_TRACEBACK
#include "traceback.h"
#endif

#include "sifs.h"

int main(int argc, char **argv)
{
#ifdef USE_TRACEBACK
sigtraceback(SIGSEGV,1);
sigtraceback(SIGABRT,1);
sigtraceback(SIGBUS,1);
sigtraceback(SIGFPE,1);
#endif

cout.setf(ios::fixed);
    cout.precision(12);

if(argc<2) 
	{
	cout <<"Usage: readsifs file\n";
	cout <<"Stores data as NRSMat (without dimensions) in file.itypeb\n";
	exit(1);
	}
--argc; ++argv;
int f=open(*argv,O_RDONLY|O_LARGEFILE);

sifs sif(f);

cout <<"SIFS headers\n";
cout <<sif<<endl;
NRSMat<REAL> x;
int itypea,itypeb,last;
REAL fcore;
int res;
do{
res=read_sifs_onel(sif,x,itypea,itypeb,last,fcore);
//cout <<x;
cout <<"read integral blocks "<<res<<" last "<<last<<" "<<itypea<<" "<<itypeb<<" "<<fcore<<"\n";
char name[256];
sprintf(name,"%s.%d",*argv,itypeb);
int g=open(name,O_WRONLY|O_LARGEFILE|O_CREAT,0666);
x.put(g,false);
close(g);
} while (res>0);

close(f);
}
