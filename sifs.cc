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

sifs::sifs(int f)
{
lseek64(f,0L,SEEK_SET);

FREC mark1,mark2;

//read first record
if(sizeof(FREC)!= read(f,&mark1,sizeof(FREC))) laerror("cannot read sif file 1a");
if(sizeof(sifs_header)!= read(f,&header,sizeof(sifs_header))) laerror("cannot read sif file 3a");
if(sizeof(FREC)!= read(f,&mark2,sizeof(FREC))) laerror("cannot read sif file 2a");
if(mark1!=mark2) laerror("record mismatch in sif file 1a");

//allocate
titles= new TITLE[header.ntitle];
nbpsy= new INT[header.nsym];
slabel= new SLABEL[header.nsym];
infos= new INT[header.ninfo];
bfnlabs = new BFNLAB[header.nbas];
etypes = new INT[header.nenergy];
energies= new REAL[header.nenergy];
mtypes= new INT[header.nmap];
map.resize(header.nmap,header.nbas);

//and read from second record
if(sizeof(FREC)!= read(f,&mark1,sizeof(FREC))) laerror("cannot read sif file 1b");
if(header.ntitle*sizeof(TITLE) != read(f,titles,header.ntitle*sizeof(TITLE))) laerror("cannot read sif file 3b");
if(header.nsym*sizeof(INT)  != read(f,nbpsy,header.nsym*sizeof(INT))) laerror("cannot read sif file 4b");
if(header.nsym*sizeof(SLABEL)  != read(f,slabel,header.nsym*sizeof(SLABEL))) laerror("cannot read sif file 5b");
if(header.ninfo*sizeof(INT)  != read(f,infos,header.ninfo*sizeof(INT))) laerror("cannot read sif file 6b");
if(header.nbas*sizeof(BFNLAB) != read(f,bfnlabs,header.nbas*sizeof(BFNLAB))) laerror("cannot read sif file 7b");
if(header.nenergy*sizeof(INT)  != read(f,etypes,header.nenergy*sizeof(INT))) laerror("cannot read sif file 8b");
if(header.nenergy*sizeof(REAL) != read(f,energies,header.nenergy*sizeof(REAL))) laerror("cannot read sif file 9b");
if(header.nmap*sizeof(INT)  != read(f,mtypes,header.nmap*sizeof(INT))) laerror("cannot read sif file 10b");
map.get(f,false);
if(sizeof(FREC)!= read(f,&mark2,sizeof(FREC))) laerror("cannot read sif file 2b");
if(mark1!=mark2) laerror("record mismatch in sif file 1b");
dataoffset=lseek64(f,0L,SEEK_CUR);

}
