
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
class Ugenerators : public NRSMat<SparseMat<double> > {
public:
	Ugenerators(): NRSMat<SparseMat<double> >() {};
	Ugenerators(const int n): NRSMat<SparseMat<double> >(n) {};
	inline SparseMat<double>& operator() (const int i, const int j) {if(i>j)NR::nrerror("redundant triangle of E indexed"); return v[j*(j-1)/2+i-1];}
	inline const SparseMat<double>& operator() (const int i, const int j) const {if(i>j)NR::nrerror("redundant triangle of E indexed"); return v[j*(j-1)/2+i-1];}
};
