#include "gbitset.h"

#ifndef FOR_VERSION
namespace gs {



  
template<> void bitset<32>::reset() { bits[0] = 0; }
template<> void bitset<64>::reset() { bits[0] = bits[1] = 0; }
template<> void bitset<96>::reset() { bits[0] = bits[1] = bits[2] = 0 ; }
template<> void bitset<128>::reset() { bits[0] = bits[1] = bits[2] =bits[3]= 0 ; }
template<> void bitset<256>::reset() { bits[0] = bits[1] = bits[2] =bits[3]=bits[4] = bits[5] = bits[6] =bits[7]= 0 ; }
template<> void bitset<512>::reset() { bits[0] = bits[1] = bits[2] =bits[3]=bits[4] = bits[5] = bits[6] =bits[7]= bits[8] = bits[9] = bits[10] =bits[11]=bits[12] = bits[13] = bits[14] =bits[15]= 0 ; }
template<> void bitset<1024>::reset() { bits[0] = bits[1] = bits[2] =bits[3]=bits[4] = bits[5] = bits[6] =bits[7]= bits[8] = bits[9] = bits[10] =bits[11]=bits[12] = bits[13] = bits[14] =bits[15]= bits[16] = bits[17] = bits[18] =bits[19]=bits[20] = bits[21] = bits[22] =bits[23]= bits[24] = bits[25] = bits[26] =bits[27]=bits[28] = bits[29] = bits[30] =bits[31]= 0 ; }


template<> void bitset<32>::set() { bits[0] = ~0UL; }
template<> void bitset<64>::set() { bits[0] = bits[1] = ~0UL; }
template<> void bitset<96>::set() { bits[0] = bits[1]= bits[2] = ~0UL; }
template<> void bitset<128>::set() { bits[0] = bits[1]= bits[2] = bits[3] = ~0UL; }
template<> void bitset<256>::set() { bits[0] = bits[1]= bits[2] = bits[3] = bits[4] = bits[5]= bits[6] = bits[7] = ~0UL; }
template<> void bitset<512>::set() { bits[0] = bits[1]= bits[2] = bits[3] = bits[4] = bits[5]= bits[6] = bits[7] = bits[8] = bits[9]= bits[10] = bits[11] = bits[12] = bits[13]= bits[14] = bits[15] = ~0UL; }
template<> void bitset<1024>::set() { bits[0] = bits[1]= bits[2] = bits[3] = bits[4] = bits[5]= bits[6] = bits[7] = bits[8] = bits[9]= bits[10] = bits[11] = bits[12] = bits[13]= bits[14] = bits[15]= bits[16] = bits[17] = bits[18] =bits[19]=bits[20] = bits[21] = bits[22] =bits[23]= bits[24] = bits[25] = bits[26] =bits[27]=bits[28] = bits[29] = bits[30] =bits[31] = ~0UL; }


template<> bitset<32>::bitset(const bitset& bs) {
	bits[0] = bs.bits[0];
}
template<> bitset<64>::bitset(const bitset& bs) 
{ 
	bits[0] = bs.bits[0];
	bits[1] = bs.bits[1];
}
template<> bitset<96>::bitset(const bitset& bs) 
{ 
	bits[0] = bs.bits[0];
	bits[1] = bs.bits[1];
	bits[2] = bs.bits[2];
}
template<> bitset<128>::bitset(const bitset& bs) 
{ 
	bits[0] = bs.bits[0];
	bits[1] = bs.bits[1];
	bits[2] = bs.bits[2];
	bits[3] = bs.bits[3];
}

template<> bitset<256>::bitset(const bitset& bs) 
{ 
	bits[0] = bs.bits[0];
	bits[1] = bs.bits[1];
	bits[2] = bs.bits[2];
	bits[3] = bs.bits[3];
	bits[4] = bs.bits[4];
	bits[5] = bs.bits[5];
	bits[6] = bs.bits[6];
	bits[7] = bs.bits[7];
}

template<> bitset<512>::bitset(const bitset& bs) 
{ 
	bits[0] = bs.bits[0];
	bits[1] = bs.bits[1];
	bits[2] = bs.bits[2];
	bits[3] = bs.bits[3];
	bits[4] = bs.bits[4];
	bits[5] = bs.bits[5];
	bits[6] = bs.bits[6];
	bits[7] = bs.bits[7];
	bits[8] = bs.bits[8];
	bits[9] = bs.bits[9];
	bits[10] = bs.bits[10];
	bits[11] = bs.bits[11];
	bits[12] = bs.bits[12];
	bits[13] = bs.bits[13];
	bits[14] = bs.bits[14];
	bits[15] = bs.bits[15];
}
template<> bitset<1024>::bitset(const bitset& bs) 
{ 
	bits[0] = bs.bits[0];
	bits[1] = bs.bits[1];
	bits[2] = bs.bits[2];
	bits[3] = bs.bits[3];
	bits[4] = bs.bits[4];
	bits[5] = bs.bits[5];
	bits[6] = bs.bits[6];
	bits[7] = bs.bits[7];
	bits[8] = bs.bits[8];
	bits[9] = bs.bits[9];
	bits[10] = bs.bits[10];
	bits[11] = bs.bits[11];
	bits[12] = bs.bits[12];
	bits[13] = bs.bits[13];
	bits[14] = bs.bits[14];
	bits[15] = bs.bits[15];
	bits[16] = bs.bits[16];
	bits[17] = bs.bits[17];
	bits[18] = bs.bits[18];
	bits[19] = bs.bits[19];
	bits[20] = bs.bits[20];
	bits[21] = bs.bits[21];
	bits[22] = bs.bits[22];
	bits[23] = bs.bits[23];
	bits[24] = bs.bits[24];
	bits[25] = bs.bits[25];
	bits[26] = bs.bits[26];
	bits[27] = bs.bits[27];
	bits[28] = bs.bits[28];
	bits[29] = bs.bits[29];
	bits[30] = bs.bits[30];
	bits[31] = bs.bits[31];
}

template<> bitset<32> bitset<32>::operator&=(const bitset& bs) {
	this->bits[0] &= bs.bits[0];
	return *this;

}
template<> bitset<64> bitset<64>::operator&=(const bitset& bs) {
	bits[0] &= bs.bits[0];
	bits[1] &= bs.bits[1];
	return *this;
}
template<> bitset<96> bitset<96>::operator&=(const bitset& bs) {
	bits[0] &= bs.bits[0];
	bits[1] &= bs.bits[1];
	bits[2] &= bs.bits[2];
	return *this;
}
template<> bitset<128> bitset<128>::operator&=(const bitset& bs) {
	bits[0] &= bs.bits[0];
	bits[1] &= bs.bits[1];
	bits[2] &= bs.bits[2];
	bits[3] &= bs.bits[3];
	return *this;
}
template<> bitset<256> bitset<256>::operator&=(const bitset& bs) {
	bits[0] &= bs.bits[0];
	bits[1] &= bs.bits[1];
	bits[2] &= bs.bits[2];
	bits[3] &= bs.bits[3];
	bits[4] &= bs.bits[4];
	bits[5] &= bs.bits[5];
	bits[6] &= bs.bits[6];
	bits[7] &= bs.bits[7];
	return *this;
}
template<> bitset<512> bitset<512>::operator&=(const bitset& bs) {
	bits[0] &= bs.bits[0];
	bits[1] &= bs.bits[1];
	bits[2] &= bs.bits[2];
	bits[3] &= bs.bits[3];
	bits[4] &= bs.bits[4];
	bits[5] &= bs.bits[5];
	bits[6] &= bs.bits[6];
	bits[7] &= bs.bits[7];
	bits[8] &= bs.bits[8];
	bits[9] &= bs.bits[9];
	bits[10] &= bs.bits[10];
	bits[11] &= bs.bits[11];
	bits[12] &= bs.bits[12];
	bits[13] &= bs.bits[13];
	bits[14] &= bs.bits[14];
	bits[15] &= bs.bits[15];
	return *this;
}
template<> bitset<1024> bitset<1024>::operator&=(const bitset& bs) {
	bits[0] &= bs.bits[0];
	bits[1] &= bs.bits[1];
	bits[2] &= bs.bits[2];
	bits[3] &= bs.bits[3];
	bits[4] &= bs.bits[4];
	bits[5] &= bs.bits[5];
	bits[6] &= bs.bits[6];
	bits[7] &= bs.bits[7];
	bits[8] &= bs.bits[8];
	bits[9] &= bs.bits[9];
	bits[10] &= bs.bits[10];
	bits[11] &= bs.bits[11];
	bits[12] &= bs.bits[12];
	bits[13] &= bs.bits[13];
	bits[14] &= bs.bits[14];
	bits[15] &= bs.bits[15];
	bits[16] &= bs.bits[16];
	bits[17] &= bs.bits[17];
	bits[18] &= bs.bits[18];
	bits[19] &= bs.bits[19];
	bits[20] &= bs.bits[20];
	bits[21] &= bs.bits[21];
	bits[22] &= bs.bits[22];
	bits[23] &= bs.bits[23];
	bits[24] &= bs.bits[24];
	bits[25] &= bs.bits[25];
	bits[26] &= bs.bits[26];
	bits[27] &= bs.bits[27];
	bits[28] &= bs.bits[28];
	bits[29] &= bs.bits[29];
	bits[30] &= bs.bits[30];
	bits[31] &= bs.bits[31];

	return *this;
}

template<> bitset<32> bitset<32>::operator&(const bitset& bs) {
  bitset<32> aux;
  aux.bits[0]=this->bits[0] & bs.bits[0];

  return aux;
}

template<> bitset<64> bitset<64>::operator&(const bitset& bs) {
  bitset<64> aux;
  aux.bits[0]=this->bits[0] & bs.bits[0];
  aux.bits[1]=this->bits[1] & bs.bits[1];

  return aux;
}


template<> bitset<32> bitset<32>::operator^=(const bitset& bs) {
	this->bits[0] ^= bs.bits[0];
	return *this;

}
template<> bitset<64> bitset<64>::operator^=(const bitset& bs) {
	bits[0] ^= bs.bits[0];
	bits[1] ^= bs.bits[1];
	return *this;
}
template<> bitset<96> bitset<96>::operator^=(const bitset& bs) {
	bits[0] ^= bs.bits[0];
	bits[1] ^= bs.bits[1];
	bits[2] ^= bs.bits[2];
	return *this;
}
template<> bitset<128> bitset<128>::operator^=(const bitset& bs) {
	bits[0] ^= bs.bits[0];
	bits[1] ^= bs.bits[1];
	bits[2] ^= bs.bits[2];
	bits[3] ^= bs.bits[3];
	return *this;
}
template<> bitset<256> bitset<256>::operator^=(const bitset& bs) {
	bits[0] ^= bs.bits[0];
	bits[1] ^= bs.bits[1];
	bits[2] ^= bs.bits[2];
	bits[3] ^= bs.bits[3];
	bits[4] ^= bs.bits[4];
	bits[5] ^= bs.bits[5];
	bits[6] ^= bs.bits[6];
	bits[7] ^= bs.bits[7];
	return *this;
}
template<> bitset<512> bitset<512>::operator^=(const bitset& bs) {
	bits[0] ^= bs.bits[0];
	bits[1] ^= bs.bits[1];
	bits[2] ^= bs.bits[2];
	bits[3] ^= bs.bits[3];
	bits[4] ^= bs.bits[4];
	bits[5] ^= bs.bits[5];
	bits[6] ^= bs.bits[6];
	bits[7] ^= bs.bits[7];
	bits[8] ^= bs.bits[8];
	bits[9] ^= bs.bits[9];
	bits[10] ^= bs.bits[10];
	bits[11] ^= bs.bits[11];
	bits[12] ^= bs.bits[12];
	bits[13] ^= bs.bits[13];
	bits[14] ^= bs.bits[14];
	bits[15] ^= bs.bits[15];
	return *this;
}

template<> bitset<1024> bitset<1024>::operator^=(const bitset& bs) {
	bits[0] ^= bs.bits[0];
	bits[1] ^= bs.bits[1];
	bits[2] ^= bs.bits[2];
	bits[3] ^= bs.bits[3];
	bits[4] ^= bs.bits[4];
	bits[5] ^= bs.bits[5];
	bits[6] ^= bs.bits[6];
	bits[7] ^= bs.bits[7];
	bits[8] ^= bs.bits[8];
	bits[9] ^= bs.bits[9];
	bits[10] ^= bs.bits[10];
	bits[11] ^= bs.bits[11];
	bits[12] ^= bs.bits[12];
	bits[13] ^= bs.bits[13];
	bits[14] ^= bs.bits[14];
	bits[15] ^= bs.bits[15];
	bits[16] ^= bs.bits[16];
	bits[17] ^= bs.bits[17];
	bits[18] ^= bs.bits[18];
	bits[19] ^= bs.bits[19];
	bits[20] ^= bs.bits[20];
	bits[21] ^= bs.bits[21];
	bits[22] ^= bs.bits[22];
	bits[23] ^= bs.bits[23];
	bits[24] ^= bs.bits[24];
	bits[25] ^= bs.bits[25];
	bits[26] ^= bs.bits[26];
	bits[27] ^= bs.bits[27];
	bits[28] ^= bs.bits[28];
	bits[29] ^= bs.bits[29];
	bits[30] ^= bs.bits[30];
	bits[31] ^= bs.bits[31];

	return *this;
}



template<> bool bitset<32>::operator<(const bitset& bs) const
{
			if ( bits[0] < bs.bits[0] ) return true;
			return false;
}

template<> bool bitset<64>::operator<(const bitset& bs) const
{
			if ( bits[0] < bs.bits[0] ) return true;
			if ( bits[0] > bs.bits[0] ) return false;
			if ( bits[1] < bs.bits[1] ) return true;;
			return false;
}
template<> bool bitset<96>::operator<(const bitset& bs) const
{
			if ( bits[0] < bs.bits[0] ) return true;
			if ( bits[0] > bs.bits[0] ) return false;
			if ( bits[1] < bs.bits[1] ) return true;
			if ( bits[1] > bs.bits[1] ) return false;
			if ( bits[2] < bs.bits[2] ) return true;
			return false;
}
template<> bool bitset<128>::operator<(const bitset& bs) const
{
			if ( bits[0] < bs.bits[0] ) return true;
			if ( bits[0] > bs.bits[0] ) return false;
			if ( bits[1] < bs.bits[1] ) return true;
			if ( bits[1] > bs.bits[1] ) return false;
			if ( bits[2] < bs.bits[2] ) return true;
			if ( bits[2] > bs.bits[2] ) return false;
			if ( bits[3] < bs.bits[3] ) return true;
			return false;
}
template<> bool bitset<256>::operator<(const bitset& bs) const
{
			if ( bits[0] < bs.bits[0] ) return true;
			if ( bits[0] > bs.bits[0] ) return false;
			if ( bits[1] < bs.bits[1] ) return true;
			if ( bits[1] > bs.bits[1] ) return false;
			if ( bits[2] < bs.bits[2] ) return true;
			if ( bits[2] > bs.bits[2] ) return false;
			if ( bits[3] < bs.bits[3] ) return true;
			if ( bits[3] > bs.bits[3] ) return false;
			if ( bits[4] < bs.bits[4] ) return true;
			if ( bits[4] > bs.bits[4] ) return false;
			if ( bits[5] < bs.bits[5] ) return true;
			if ( bits[5] > bs.bits[5] ) return false;
			if ( bits[6] < bs.bits[6] ) return true;
			if ( bits[6] > bs.bits[6] ) return false;
			if ( bits[7] < bs.bits[7] ) return true;
			return false;
}
template<> bool bitset<512>::operator<(const bitset& bs) const
{
			if ( bits[0] < bs.bits[0] ) return true;
			if ( bits[0] > bs.bits[0] ) return false;
			if ( bits[1] < bs.bits[1] ) return true;
			if ( bits[1] > bs.bits[1] ) return false;
			if ( bits[2] < bs.bits[2] ) return true;
			if ( bits[2] > bs.bits[2] ) return false;
			if ( bits[3] < bs.bits[3] ) return true;
			if ( bits[3] > bs.bits[3] ) return false;
			if ( bits[4] < bs.bits[4] ) return true;
			if ( bits[4] > bs.bits[4] ) return false;
			if ( bits[5] < bs.bits[5] ) return true;
			if ( bits[5] > bs.bits[5] ) return false;
			if ( bits[6] < bs.bits[6] ) return true;
			if ( bits[6] > bs.bits[6] ) return false;
			if ( bits[7] < bs.bits[7] ) return true;
			if ( bits[7] > bs.bits[7] ) return false;
			if ( bits[8] < bs.bits[8] ) return true;
			if ( bits[8] > bs.bits[8] ) return false;
			if ( bits[9] < bs.bits[9] ) return true;
			if ( bits[9] > bs.bits[9] ) return false;
			if ( bits[10] < bs.bits[10] ) return true;
			if ( bits[10] > bs.bits[10] ) return false;
			if ( bits[11] < bs.bits[11] ) return true;
			if ( bits[11] > bs.bits[11] ) return false;
			if ( bits[12] < bs.bits[12] ) return true;
			if ( bits[12] > bs.bits[12] ) return false;
			if ( bits[13] < bs.bits[13] ) return true;
			if ( bits[13] > bs.bits[13] ) return false;
			if ( bits[14] < bs.bits[14] ) return true;
			if ( bits[14] > bs.bits[14] ) return false;
			if ( bits[15] < bs.bits[15] ) return true;

			return false;
}
template<> bool bitset<1024>::operator<(const bitset& bs) const
{
			if ( bits[0] < bs.bits[0] ) return true;
			if ( bits[0] > bs.bits[0] ) return false;
			if ( bits[1] < bs.bits[1] ) return true;
			if ( bits[1] > bs.bits[1] ) return false;
			if ( bits[2] < bs.bits[2] ) return true;
			if ( bits[2] > bs.bits[2] ) return false;
			if ( bits[3] < bs.bits[3] ) return true;
			if ( bits[3] > bs.bits[3] ) return false;
			if ( bits[4] < bs.bits[4] ) return true;
			if ( bits[4] > bs.bits[4] ) return false;
			if ( bits[5] < bs.bits[5] ) return true;
			if ( bits[5] > bs.bits[5] ) return false;
			if ( bits[6] < bs.bits[6] ) return true;
			if ( bits[6] > bs.bits[6] ) return false;
			if ( bits[7] < bs.bits[7] ) return true;
			if ( bits[7] > bs.bits[7] ) return false;
			if ( bits[8] < bs.bits[8] ) return true;
			if ( bits[8] > bs.bits[8] ) return false;
			if ( bits[9] < bs.bits[9] ) return true;
			if ( bits[9] > bs.bits[9] ) return false;
			if ( bits[10] < bs.bits[10] ) return true;
			if ( bits[10] > bs.bits[10] ) return false;
			if ( bits[11] < bs.bits[11] ) return true;
			if ( bits[11] > bs.bits[11] ) return false;
			if ( bits[12] < bs.bits[12] ) return true;
			if ( bits[12] > bs.bits[12] ) return false;
			if ( bits[13] < bs.bits[13] ) return true;
			if ( bits[13] > bs.bits[13] ) return false;
			if ( bits[14] < bs.bits[14] ) return true;
			if ( bits[14] > bs.bits[14] ) return false;
			if ( bits[15] < bs.bits[15] ) return true;
			if ( bits[15] > bs.bits[15] ) return false;
			if ( bits[16] < bs.bits[16] ) return true;
			if ( bits[16] > bs.bits[16] ) return false;
			if ( bits[17] < bs.bits[17] ) return true;
			if ( bits[17] > bs.bits[17] ) return false;
			if ( bits[18] < bs.bits[18] ) return true;
			if ( bits[18] > bs.bits[18] ) return false;
			if ( bits[19] < bs.bits[19] ) return true;
			if ( bits[19] > bs.bits[19] ) return false;
			if ( bits[20] < bs.bits[20] ) return true;
			if ( bits[20] > bs.bits[20] ) return false;
			if ( bits[21] < bs.bits[21] ) return true;
			if ( bits[21] > bs.bits[21] ) return false;
			if ( bits[22] < bs.bits[22] ) return true;
			if ( bits[22] > bs.bits[22] ) return false;
			if ( bits[23] < bs.bits[23] ) return true;
			if ( bits[23] > bs.bits[23] ) return false;
			if ( bits[24] < bs.bits[24] ) return true;
			if ( bits[24] > bs.bits[24] ) return false;
			if ( bits[25] < bs.bits[25] ) return true;
			if ( bits[25] > bs.bits[25] ) return false;
			if ( bits[26] < bs.bits[26] ) return true;
			if ( bits[26] > bs.bits[26] ) return false;
			if ( bits[27] < bs.bits[27] ) return true;
			if ( bits[27] > bs.bits[27] ) return false;
			if ( bits[28] < bs.bits[28] ) return true;
			if ( bits[28] > bs.bits[28] ) return false;
			if ( bits[29] < bs.bits[29] ) return true;
			if ( bits[29] > bs.bits[29] ) return false;
			if ( bits[30] < bs.bits[30] ) return true;
			if ( bits[30] > bs.bits[30] ) return false;
			if ( bits[31] < bs.bits[31] ) return true;

			return false;
}

template<> bool bitset<32>::operator==(const bitset& bs) const
{
			return bits[0] == bs.bits[0];
}
template<> bool bitset<64>::operator==(const bitset& bs) const
{
			
			if ( bits[1] != bs.bits[1] ) return false;
			
			return bits[0] == bs.bits[0];
}
template<> bool bitset<96>::operator==(const bitset& bs) const
{
			if ( bits[2]!= bs.bits[2] ) return false;
			
			if ( bits[1] != bs.bits[1] ) return false;
			
			return bits[0] == bs.bits[0];
}
template<> bool bitset<128>::operator==(const bitset& bs) const
{
			if ( bits[3]!= bs.bits[3] ) return false;
			if ( bits[2]!= bs.bits[2] ) return false;
			
			if ( bits[1] != bs.bits[1] ) return false;
			
			return bits[0] == bs.bits[0];
}
template<> bool bitset<256>::operator==(const bitset& bs) const
{
			if ( bits[7]!= bs.bits[7] ) return false;
			if ( bits[6]!= bs.bits[6] ) return false;
			
			if ( bits[5] != bs.bits[5] ) return false;
			if ( bits[4] != bs.bits[4] ) return false;
			
			if ( bits[3]!= bs.bits[3] ) return false;
			if ( bits[2]!= bs.bits[2] ) return false;
			
			if ( bits[1] != bs.bits[1] ) return false;
			
			return bits[0] == bs.bits[0];
}
template<> bool bitset<512>::operator==(const bitset& bs) const
{
			if ( bits[15]!= bs.bits[15] ) return false;
			if ( bits[14]!= bs.bits[14] ) return false;
			
			if ( bits[13] != bs.bits[13] ) return false;
			if ( bits[12] != bs.bits[12] ) return false;
			
			if ( bits[11]!= bs.bits[11] ) return false;
			if ( bits[10]!= bs.bits[10] ) return false;
			
			if ( bits[9] != bs.bits[9] ) return false;
			if ( bits[8] != bs.bits[8] ) return false;

			if ( bits[7]!= bs.bits[7] ) return false;
			if ( bits[6]!= bs.bits[6] ) return false;
			
			if ( bits[5] != bs.bits[5] ) return false;
			if ( bits[4] != bs.bits[4] ) return false;
			
			if ( bits[3]!= bs.bits[3] ) return false;
			if ( bits[2]!= bs.bits[2] ) return false;
			
			if ( bits[1] != bs.bits[1] ) return false;
			
			return bits[0] == bs.bits[0];
}
template<> bool bitset<1024>::operator==(const bitset& bs) const
{
			if ( bits[31]!= bs.bits[31] ) return false;
			if ( bits[30]!= bs.bits[30] ) return false;
			
			if ( bits[29] != bs.bits[29] ) return false;
			if ( bits[28] != bs.bits[28] ) return false;
			
			if ( bits[27]!= bs.bits[27] ) return false;
			if ( bits[26]!= bs.bits[26] ) return false;
			
			if ( bits[25] != bs.bits[25] ) return false;
			if ( bits[24] != bs.bits[24] ) return false;

			if ( bits[23]!= bs.bits[23] ) return false;
			if ( bits[22]!= bs.bits[22] ) return false;
			
			if ( bits[21] != bs.bits[21] ) return false;
			if ( bits[20] != bs.bits[20] ) return false;
			
			if ( bits[19]!= bs.bits[19] ) return false;
			if ( bits[18]!= bs.bits[18] ) return false;
			
			if ( bits[17] != bs.bits[17] ) return false;
			
			if ( bits[16] != bs.bits[16] ) return false;

			if ( bits[15]!= bs.bits[15] ) return false;
			if ( bits[14]!= bs.bits[14] ) return false;
			
			if ( bits[13] != bs.bits[13] ) return false;
			if ( bits[12] != bs.bits[12] ) return false;
			
			if ( bits[11]!= bs.bits[11] ) return false;
			if ( bits[10]!= bs.bits[10] ) return false;
			
			if ( bits[9] != bs.bits[9] ) return false;
			if ( bits[8] != bs.bits[8] ) return false;

			if ( bits[7]!= bs.bits[7] ) return false;
			if ( bits[6]!= bs.bits[6] ) return false;
			
			if ( bits[5] != bs.bits[5] ) return false;
			if ( bits[4] != bs.bits[4] ) return false;
			
			if ( bits[3]!= bs.bits[3] ) return false;
			if ( bits[2]!= bs.bits[2] ) return false;
			
			if ( bits[1] != bs.bits[1] ) return false;
			
			return bits[0] == bs.bits[0];
}


}
#endif
  

