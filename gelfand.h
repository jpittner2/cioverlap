typedef double REAL;
typedef /*signed*/ char occnum; //signed type is crucial to ensure correct processing of tests >=0 in loops

//pozdeji automaticky ukladat jen paldusova pole kdyz maxoc<=2 a mat. elementy pocitat z paldusovych poli, pokud budou dostupne

//indexed from 1
class gelfweight : public NRVec<occnum> {
public:
        gelfweight(): NRVec<occnum>() {};
        gelfweight(const int n):NRVec<occnum>(n) {};
	inline occnum& operator[](const int i) {return v[i-1];}
	inline const occnum& operator[](const int i) const {return v[i-1];}
};
extern ostream& operator<<(ostream &s, const gelfweight &x);


//this inheritance makes a convenient, but not the most efficient implementation, since reference counting is not essential here

class gelfpat : public NRSMat<occnum> {
public:
	gelfpat(): NRSMat<occnum>() {};
	gelfpat(const int n):NRSMat<occnum>(n) {};
	gelfpat(const gelfpat &rhs) : NRSMat<occnum>(rhs) {};
	inline const occnum& operator() (const int i, const int j) const {return v[i-1+(nn+j+1)*(nn-j)/2];}
	inline occnum& operator() (const int i, const int j)  {return v[i-1+(nn+j+1)*(nn-j)/2];}
	void check(bool onlyfirstline=0) const;
	//NOTE: operators < > == != ASSUME THE SAME TOP ROW - patterns belonging to the same basis
	//storage order of the patterns corresponds to lexicographic order
	inline bool operator==(const gelfpat &rhs) const {return !memcmp(v+nn,rhs.v+nn,sizeof(occnum)*nn*(nn-1)/2);}
	inline int operator!=(const gelfpat &rhs) const {return memcmp(v+nn,rhs.v+nn,sizeof(occnum)*nn*(nn-1)/2);}
	inline bool operator<(const gelfpat &rhs) const {return memcmp(v+nn,rhs.v+nn,sizeof(occnum)*nn*(nn-1)/2)<0;}
	inline bool operator>(const gelfpat &rhs) const {return memcmp(v+nn,rhs.v+nn,sizeof(occnum)*nn*(nn-1)/2)>0;}
	int find(const gelfpat *basis, int bassize) const;
	void weight(gelfweight &w) const; //calculate its weight
	int irrepdim() const; //size of the gelfand basis generated from this pattern (depends on the top row only)
	//@@@konverze weyl tabl, paldus array
};
extern istream& operator>>(istream  &s, gelfpat &x);
extern ostream& operator<<(ostream &s, const gelfpat &x);


//define an extra class just to overload operator() to index it from 1 as is usual
class Ugenerators : public NRSMat<SparseMat<REAL> > {
public:
	Ugenerators(): NRSMat<SparseMat<REAL> >() {};
	Ugenerators(const int n): NRSMat<SparseMat<REAL> >(n) {};
	inline bool transp(const int i, const int j) const {return i>j;}// remember when transposed value is returned by the inherited operator()
 	inline const SparseMat<double>& operator() (const int i, const int j) const {return i>j? v[i*(i-1)/2+j-1] : v[j*(j-1)/2+i-1];}
 	inline  SparseMat<double>& operator() (const int i, const int j) {return i>j? v[i*(i-1)/2+j-1] : v[j*(j-1)/2+i-1];}
};


//general routine for contraction of operator with CI vectors, each of them can be dense or sparse
//not OK for complex-valued
template <class oper, class vector>
inline REAL contract(const oper &op, const bool tr, const vector &bra, const vector &ket)
{
return tr?ket*(op*bra):bra*(op*ket);
}

//and specialization for bra,ket==sparse matrix with one dimension ==1
template <class T>
inline T contract(const SparseMat<T> &op, const bool tr, const SparseMat<T> &bra, const SparseMat<T> &ket)
{
if(bra.nrows()!=1 && bra.ncols()!=1 || ket.nrows()!=1 && ket.ncols()!=1 ) NR::nrerror("dimension of bra or ket != 1 in contract");

SparseMat<T> tmp(tr?op.ncols():op.nrows(),1),result(1,1); 

tmp.gemm((T)0,op,tr?'t':'n',ket,ket.nrows()==1?'t':'n',(T)1);
result.gemm((T)1,bra,bra.ncols()==1?'t':'n',tmp,'n',(T)1);

return result.trace();
}

//functions for CI coupling coefficients
extern int gelfpat_gener(const gelfpat &g);
extern SparseMat<REAL> twobodyop(const Ugenerators &E, const int r,const int s,const int t,const int u,const bool onlyhalf=1,const bool normal=1);
extern SparseMat<REAL> symtwobodyop(const Ugenerators &E, const int r,const int s,const int t,const int u,const bool onlyhalf=1,const bool normal=1);

