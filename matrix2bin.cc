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

cout.setf(ios::fixed);
    cout.precision(12);

bool dim=false;

if(argc>2 && !strcmp(*++argv,"-d")) dim=true;

NRMat<double> a;
cin>>a;
int f=open(*++argv,O_CREAT|O_TRUNC|O_WRONLY,0666);
a.put(f,dim);
close(f);

}
