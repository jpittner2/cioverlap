#include "drt.h"

//generate paldus table from gelfand one
paldustab::paldustab(const gelfpat &g) :  NRVec<abcrow>(g.orbnum())
{
for(int i=g.orbnum(); i>0; --i)
	{
	if(g(1,i)>2) laerror("Gelfand pattern not representable as Paldus table");
	int j=1;
	v[i-1].a=0; while(j<=i) if(g(j++,i)==2) ++v[i-1].a; else {j--; break;}
	v[i-1].b=0; while(j<=i) if(g(j++,i)==1) ++v[i-1].b; else {j--; break;}
	v[i-1].c= i-v[i-1].b-v[i-1].a;
	}
}

//I/O of paldus tables

istream& operator>>(istream  &s, abcrow &x)
{
int a,b,c;

        cin >>a >>b >>c;
        x.a=a; x.b=b; x.c=c;
return s;
}


istream& operator>>(istream  &s, paldustab &x)
{
int n;
cin>>n;
x.resize(n);
for(int i=x.size(); i>0; --i)
        {
        cin >>x[i];
	if(x[i].a+x[i].b+x[i].c!=i) laerror("inconsistency in paldus table input");
        }
return s;
}

ostream& operator<<(ostream &s, const abcrow &x)
{
s <<(int) x.a <<" "<<(int)x.b <<" "<<(int)x.c<<"\n";
return s;
}

ostream& operator<<(ostream &s, const paldustab &x)
{
for(int i=x.size(); i>0; --i) s <<x[i];
return s;
}


//DRT  stuff

ABCdelta abcdelta[4]={{0,0,1},{0,1,0},{1,-1,1},{1,0,0}};

const abcrow abcrow::operator+(const ABCdelta &d)
                {
                abcrow r;
                if(d.b+b>=0)
                        {
                        r.a=a+d.a;
                        r.b=b+d.b;
                        r.c=c+d.c;
                        r.error=0;
                        }
                else
                        r.error=1;
                return r;
                }

const abcrow abcrow::operator-(const ABCdelta &d)
                {
                abcrow r;
                int t;
                r.error=0;
                t=a-d.a; if(t<0) r.error=1; r.a=t;
                t=b-d.b; if(t<0) r.error=1; r.b=t;
                t=c-d.c; if(t<0) r.error=1; r.c=t;
                return r;
                };


//very straightforward search
//if high perf search was an issue, AFTER generation of the drt its levels
//might be indexed by array of pointers and sorted and subsequent searches
//done by bisections

drtentry *findabc(const abcrow &abc, drtentry *list)
{
drtentry *p;
p=list;
while(p)
	{
	if(abc == p->abc) return p;
	p= p->next;
	}
return p;
}


drt::drt(const abcrow &toprow) //generate whole DRT for given top row
{
norb=toprow.a+toprow.b+toprow.c;
list = new drtentry* [norb+1];

//generate all distinct rows

list[norb] = new drtentry(toprow);
for(int i=norb-1; i>=0; --i)
	{
	list[i]=NULL;
	drtentry *source=list[i+1];
	while(source) //for all entries of previous row
		{
		for(int step=0; step<4; ++step) //try all step vectors
			{
			abcrow tmp= source->abc - abcdelta[step];
			if(!tmp.error)
				{
				drtentry *exists=findabc(tmp,list[i]);
				if(!exists)
					{
					exists=new drtentry(tmp);
					exists->next=list[i];
					list[i]=exists;
					}
				//in any case, setup the chaining pointers	
				exists->upchain[step]=source;
				source->downchain[step]=exists;
				}
			}
		source = source->next;
		}
	}
//check that at level 0 there is single zero entry
if(list[0]->next || list[0]->abc.a || list[0]->abc.b ||list[0]->abc.c )
	laerror("inconsistency in drt generation");
}


drt::~drt()
{
if(list)
	{
	int i;
	for(i=0; i<=norb; i++)
		{
		drtentry *p=list[i];
		while(p) {drtentry *q= p->next; delete p; p=q;}
		}
	delete[] list;
	}
}


extern ostream& operator<<(ostream &s, const drt &d)
{
drtentry **list=d.getlist();
if(!list || d.orbnum()==0) return s;
for(int i=d.orbnum(); i>=0; i--)
	{
	s << "DRT Level "<<i<<":\n";
	drtentry *p=list[i];
	while(p) 
		{
		s <<"        "<<p->abc;
		p=p->next;
		}
	}
return s;
}


//transformation between paldus array and path in shavitt graph (drt)
//actually we do not need DRT in principle, but let's follow pointers instead of adding numbers
paldustab::paldustab(const shavittpath &s, const drt &d)
{
}


shavittpath::shavittpath(const paldustab &p) : NRVec<stepnumber>(p.numorb())
{
for(i=nn-1; i>=0; --i)
	{
	v[i]
	}
}

ostream& operator<<(ostream &s, const shavittpath &s)
{
for(int i=s.size()-1; i>=0; --i)  s<< '0'+s[i];
s<<"\n";
return s;
}


