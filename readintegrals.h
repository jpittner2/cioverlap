#ifndef _readintegrals_included
#define _readintegrals_included

//routine to read integrals ... the same aces2old interface like for masik's program to keep it simple
//note, aces interface writes the fock elements, not the one-electron integrals
//but this can be circumvented by restarting a cationic job removing all electrons

typedef index4type packedindex[sizeof(int)/sizeof(unsigned char)]; //check for 64-bit architecture

typedef enum interface {aces2old,ascii,binary} interface;

extern int readintegrals(OneElInt &onelint, fourindex<index4type,REAL> *twoelint, SparseMat<REAL> *h, const Ugenerators &E, REAL &ecore, interface source=binary, const bool incl2el=1, const bool inverseorb=false);

#endif
