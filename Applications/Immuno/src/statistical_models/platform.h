#ifndef __PLATFORM__
#define __PLATFORM__
//#undef __GNUC__
#ifdef __GNUC__
#	define __CLASS typename
#	define __NMODETYPE std::_Ios_Openmode
#else
#	define __CLASS
#	define __NMODETYPE int
#endif
#endif
