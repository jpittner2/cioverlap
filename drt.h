#ifndef _DRT_H_
#define _DRT_H_

#include <list>

#include "vec.h"
#include "gelfand.h"

typedef index4type orbindex;

struct abcrow;

struct ABCdelta
	{
	int a;
	int b;
	int c;
	const bool operator==(const ABCdelta &rhs) const
		{return !memcmp(this,&rhs,sizeof(ABCdelta));};
	};

extern ABCdelta abcdelta[4];

struct abcrow
	{
	orbindex a;
	orbindex b;
	orbindex c;
	orbindex error;//compiler would pad the space anyway, use this as a bool flag
	const abcrow operator+(const ABCdelta &d) const;
        const abcrow operator-(const ABCdelta &d) const;
	const ABCdelta operator-(const abcrow &rhs) const;
	const bool operator>(const abcrow &rhs) const
		{
		if(a!=rhs.a) return a>rhs.a;
		if(b!=rhs.b) return b>rhs.b;
		if(c!=rhs.c) return c>rhs.c;
		return 0;
		}//might be done more efficiently
	const bool operator==(const abcrow &rhs) const
		{
		return a==rhs.a && b==rhs.b && c==rhs.c; //do not care about error (efficiency?)
		};
	};


extern istream& operator>>(istream  &s, abcrow &x);
extern ostream& operator<<(ostream &s, const abcrow &x);

class shavittpath;
class drt;

class paldustab : public NRVec<abcrow> 
	{
public:
	paldustab(): NRVec<abcrow>() {};
	paldustab(const int n): NRVec<abcrow>(n) {};
	paldustab(const paldustab &rhs) : NRVec<abcrow>(rhs) {};
	explicit paldustab(const gelfpat &g); //generate paldus table from a gelfand one
	explicit paldustab(const shavittpath &s, const drt &d);
	//indexing from 1
	abcrow & operator[](const int i) {return v[i-1];};
        const abcrow & operator[](const int i) const {return v[i-1];};
	const int orbnum() const {return nn;} //just alias to size
	const int electrons() const {return 2*v[nn-1].a+v[nn-1].b;}
	const int spin2() const {return v[nn-1].b;}
	void weight(gelfweight &w) const; //calculate its weight
	};

extern istream& operator>>(istream  &s, paldustab &x);
extern ostream& operator<<(ostream &s, const paldustab &x);


//note - we might use iterators or STL lists, but let's do it simply the C way here
//the chaining might be tricky and dependent on the implementation of iterator anyway
typedef int lexindex;

struct drtentry
	{
	abcrow abc;
	lexindex lexx; 
	lexindex lexy[4]; 
	struct drtentry * upchain[4];
	struct drtentry * downchain[4];
	struct drtentry *next;
	drtentry() {memset(this,0,sizeof(drtentry));};//guarantee zero pointers
	drtentry(const abcrow&rhs) {memset(this,0,sizeof(drtentry)); abc=rhs;};
	};

extern drtentry *findabc(const abcrow&abc, drtentry *list);


class drt  //copy constructor and assingment might be implemented if needed, using reference counting 
	{
	int norb;
	struct drtentry **list;
public:
	drt(): norb(0), list(NULL) {};
	drt(const abcrow &toprow);
	~drt();
	const int orbnum() const {return norb;}
	const int electrons() const {return 2*list[norb]->abc.a+list[norb]->abc.b;}
	const int spin2() const {return list[norb]->abc.b;}
	struct drtentry **getlist() const {return list;}
	const struct drtentry * operator[](const int i) const {return list[i];}
	};

extern ostream& operator<<(ostream &s, const drt &d);

typedef unsigned char stepnumber; //actually 2 bits per step are sufficient, some packing might be possible

class shavittpath : public NRVec<stepnumber>
//note: 0-th element is the highest level - to facilitate lexicographic comparison
	{
public:
	shavittpath() : NRVec<stepnumber> () {};
	shavittpath(const int n) : NRVec<stepnumber> (n) {};
	shavittpath(const shavittpath &rhs) : NRVec<stepnumber>(rhs) {};
	explicit shavittpath(const paldustab &p);
	void weight(gelfweight &w) const; //calculate its weight
	//operator== inherited, comparisons are in lexicographic gelfand order
	const bool operator>(const shavittpath &rhs) const {return memcmp(v,rhs.v,nn*sizeof(stepnumber)) <0;};
	const bool operator<(const shavittpath &rhs) const {return memcmp(v,rhs.v,nn*sizeof(stepnumber)) >0;};
	const lexindex index(const drt &d) const;
	const int orbnum() const {return nn;};
	};

extern ostream& operator<<(ostream &o, const shavittpath &s);

//generation of all paths in the shavitt graph
extern int shavitt_gener(const drt &d, NRVec<shavittpath> *drtbasis, void (*process)(const shavittpath &));

//@@@to be done
//matrix elements of E's in the drt-shavittpath representation
//for given i,j: run over shavittpath basis Phi, calculate E(ij) Phi to be usable in direct-ci approach; if needed running over all Phi assemble sparse matrix representation of E(ij)
//use loop-segment based algorithm, raising only


//conversion of a CI vector from the drt==gelfand basis to slater determinants

typedef short spinorbindex; // - sign == beta, char would limit to 128 orbitals

class slaterdet : public NRVec<spinorbindex>
	{
public:
	slaterdet() : NRVec<spinorbindex>() {};
	slaterdet(const int nelec) : NRVec<spinorbindex>(nelec) {};
	slaterdet(const slaterdet &rhs) : NRVec<spinorbindex>(rhs) {};
	const int electrons() const {return nn;};
	};

extern int spinfunctions(std::list<shavittpath> &list, const shavittpath &p, const drt &d); //note - we might precalculate the # of safs and replace the list by array

extern const NRMat<unsigned char> alphabeta(const int nsingles,const int nalpha); //generate permutations of alpha and beta spins (beta = 1, alpha =0)

extern NRVec<slaterdet> slaterdets(const shavittpath &p, const int nelectrons, const int spin2);

//single conversion coefficient (if performance is needed, something could be saved by doing whole batch of slaterdets at once)
extern double slatercoef(const shavittpath &p, const drt &d, const slaterdet &s);

//generate little dense matrix of transformations from safs to dets for a fixed weight
extern const NRMat<double> safs_slater(std::list<shavittpath> &list, const drt &d, const NRVec<slaterdet> &slaters);

//@@@implement the import of the columbus truncated-CI drt
//to make it independent on our little fci
//if the import includes the lexy values, the index() should automatically work also for a general truncated CI
//posssibly they store explicitly only "internal" part of DRT, take this into account...

//generate sparse matrix for the whole CI vector trafo and the basis of slater dets
//? will need an array of flags to note the already processed safs
//will we correctly generate all lex. paths from an imported drt? hope yes!

extern const SparseMat<double> CItrafo(@@@bigslaterlist, const drt &d); //@@@ finish this

//@@@make a separate main for the conversion stuff, test it on the little H2O fci vs. gamess

#endif
