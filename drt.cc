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
	v[i-1].error=0;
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

const abcrow abcrow::operator+(const ABCdelta &d) const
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


const abcrow abcrow::operator-(const ABCdelta &d) const
                {
                abcrow r;
                int t;
                r.error=0;
                t=a-d.a; if(t<0) r.error=1; r.a=t;
                t=b-d.b; if(t<0) r.error=1; r.b=t;
                t=c-d.c; if(t<0) r.error=1; r.c=t;
                return r;
                };

const ABCdelta abcrow::operator-(const abcrow &rhs) const
{
ABCdelta r;
r.a=a;
r.b=b;
r.c=c;
r.a-=rhs.a;
r.b-=rhs.b;
r.c-=rhs.c;
return r;
}


//linear search, bisection would be possible if needed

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


//insert into the list on a lexicographic position
drtentry *insertabc(const abcrow &abc, drtentry **list)
{
drtentry *n,*p,*last;
last=p= *list;
while(p)
        {
        if(abc == p->abc) return p;
	if(abc > p->abc) break;
	last=p;
        p= p->next;
        }
n=new drtentry(abc);
if(*list == NULL) *list=n;
else //insert into the list
	{
	last->next=n;
	n->next=p; //might be NULL
	}
return n;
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
				drtentry *currpos;
				currpos=insertabc(tmp,list+i);
				currpos->upchain[step]=source;
				source->downchain[step]=currpos;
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
paldustab::paldustab(const shavittpath &s, const drt &d) : NRVec<abcrow>(d.orbnum())
{
if(nn != s.size()) laerror("incompatible DRT and Shavitt path");
const drtentry *p=d[nn];
v[nn-1] = p->abc;
for(int i=nn-1; i>0; --i)
	{
	p= p->downchain[s[i]];
	v[i-1] = p->abc;
	}
}


shavittpath::shavittpath(const paldustab &p) : NRVec<stepnumber>(p.orbnum())
{
abcrow zero;
zero.a=zero.b=zero.c=0;
for(int i=nn; i>0; --i)
	{
	ABCdelta d;
	int k;
	d= p[i] - (i>1? p[i-1] : zero);
	for(k=0; k<4; ++k)  if(d == abcdelta[k]) goto found;
	laerror("illegal paldus table");
	found:
	v[i-1]=k;
	}
}

ostream& operator<<(ostream &o, const shavittpath &s)
{
for(int i=s.size()-1; i>=0; --i)  o<< (char) ('0'+s[i]);
o<<"\n";
return o;
}


//@@@ vsechny cesty v lex drt - jiny zpusob gelf. baze!
