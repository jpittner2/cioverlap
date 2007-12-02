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


int main(int argc, char **argv)
{
#ifdef USE_TRACEBACK
sigtraceback(SIGSEGV,1);
sigtraceback(SIGABRT,1);
sigtraceback(SIGBUS,1);
sigtraceback(SIGFPE,1);
#endif

cout.setf(ios::scientific);
    cout.precision(16);

int dim=0;
if(argc>2 && !strcmp(*++argv,"-d")) {sscanf(*++argv,"%d",&dim);}

NRSMat<double> a;
if(dim>0) a.resize(dim);
int f=open(*++argv,O_RDONLY);
a.get(f,dim==0);
close(f);
cout <<a;

}
