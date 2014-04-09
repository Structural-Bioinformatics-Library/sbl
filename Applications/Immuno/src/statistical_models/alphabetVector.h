#ifndef __alphabetVector__
#define __alphabetVector__

#include <vector>

template <class Alphabet, class ElementType>
class alphabetVector
{
private:
	std::vector<ElementType> m_v;
public:
	typedef typename std::vector<ElementType>::reference refType;
	alphabetVector(): m_v(Alphabet::size()){}
	alphabetVector(const alphabetVector &x):m_v(x.m_v){}
	inline refType operator [] (typename Alphabet::SymbolType a){
		return m_v[Alphabet::ordinal(a)];}
};

#endif