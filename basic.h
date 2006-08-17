#ifndef _basic_h
#define _basic_h
typedef double REAL;
typedef unsigned long lexindex;
typedef unsigned char index4type;
typedef index4type orbindex;
typedef short spinorbindex;
typedef /*signed*/ char occnum; //signed type is crucial to ensure correct processing of tests >=0 in loops
typedef unsigned char index4type; //must be able to hold up to number of orbitals ... possibly enlarge to unsigned short

typedef NRSMat_from1<REAL> OneElInt;
typedef NRSMat_from1<SparseMat<REAL> > Ugenerators;
typedef NRVec<NRSMat_from1<SparseMat<REAL> > > Ugenerators_resorted;


#endif
