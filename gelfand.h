
typedef /*signed*/ char occnum; //signed type is crucial to ensure correct processing of tests >=0 in loops

//pozdeji automaticky ukladat jen paldusova pole kdyz maxoc<=2 a mat. elementy pocitat z paldusovych poli, pokud budou dostupne

class gelfpat : public NRSMat<occnum> {
public:
	gelfpat(): NRSMat<occnum>() {};
	gelfpat(const int n):NRSMat<occnum>(n) {};
	gelfpat(const gelfpat &rhs) : NRSMat<occnum>(rhs) {};
	inline const occnum& operator() (const int i, const int j) const {return v[i-1+(nn+j+1)*(nn-j)/2];}
	inline occnum& operator() (const int i, const int j)  {return v[i-1+(nn+j+1)*(nn-j)/2];}
	void check(bool onlyfirstline=0) const;
	//@@@operators < > == !=
	//@@@konverze weyl tabl, paldus array
	//@@@vypocet weight
	//@@@find(gelfpat *basis, ibas)
};


extern istream& operator>>(istream  &s, gelfpat &x);

extern ostream& operator<<(ostream &s, const gelfpat &x);
