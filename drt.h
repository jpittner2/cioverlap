#ifndef _DRT_H_
#define _DRT_H_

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
	drtentry() {memset(this,0,sizeof(class drtentry));};//guarantee zero pointers
	drtentry(const abcrow&rhs) {memset(this,0,sizeof(class drtentry)); abc=rhs;};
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
	void weight(const drt &d, gelfweight &w) const; //calculate its weight
	//operator== inherited, comparisons are in lexicographic gelfand order
	const bool operator>(const shavittpath &rhs) const {return memcmp(v,rhs.v,nn*sizeof(stepnumber)) <0;};
	const bool operator<(const shavittpath &rhs) const {return memcmp(v,rhs.v,nn*sizeof(stepnumber)) >0;};
	const lexindex index(const drt &d) const;
	};

extern ostream& operator<<(ostream &s, const shavittpath &s);

//generation of all paths in the shavitt graph
extern int shavitt_gener(const drt &d, NRVec<shavittpath> *drtbasis, void (*process)(const shavittpath &));

//@@@to be done
//matrix elements of E's in the drt-shavittpath representation
//explicit (compressed) storage of shavittpath basis necessary, bisection search?
//for given i,j: run over shavittpath basis Phi, calculate E(ij) Phi to be usable in direct-ci approach; if needed running over all Phi assemble sparse matrix representation of E(ij)
//use loop-segment based algorithm, raising only

//conversion of a CI vector from the drt==gelfand basis to slater determinants

#endif
