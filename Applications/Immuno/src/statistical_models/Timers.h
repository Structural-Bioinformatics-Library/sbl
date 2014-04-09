#ifndef __TIMERS__
#define __TIMERS__
#include <ctime>
#include <iostream>

//#define SDK
#ifdef SDK
//#define NOMINMAX
#include <Windows.h>
#endif
/*
#include <sys/param.h>
#include <sys/times.h>
#include <sys/types.h>
*/

//
//The basic windows clock tick usually is 10 ms (on a PC without intel hyperthreading) or 15.625 ms (on a PC with intel hyperthreading). But since the time value you used increments in multiples of 1ms, you observe increments of 15 or 16 ms. 
//
//http://www.eggheadcafe.com/software/aspnet/31647189/reg-method-execution-tim.aspx
//
//GetThreadTimes appears to have no better resolution than the system clock, 15ms on a
//multiprocessor.
//
//http://bytes.com/forum/thread156502.html
//For windows since NT 3.1 the millisecond timers update
//roughly every 16 milliseconds. 
//
//http://groups.google.ch/group/comp.lang.c++/browse_frm/thread/d2311bd443c376b/a0c413f34baf1a7f
//
//OJOOOOOO correr en realtime, arregla?
//http://blog.kalmbachnet.de/?postid=28
//
//start /b /realtime <command>


using namespace std;
class timer {
	clock_t t0;

#ifdef SDK
	//DWORD dwKernelT0;
	//DWORD dwUserT0;
	FILETIME kernelT0,userT0;
	
	HANDLE hProcess;
	
	//////////INCORRECT FOR WINDOWS 64 bits
/*	DWORD fileTime2DWORD_seconds(FILETIME & ft){
		__int64 i64 = *((__int64 *) &ft);
		return (DWORD) (i64 / 10000000U);
	}
*/
	//////////INCORRECT FOR WINDOWS 64 bits
	//http://msdn.microsoft.com/en-us/library/aa383742(VS.85).aspx
	DWORD fileTime2DWORD_milliseconds(FILETIME & ft){
		__int64 i64 = *((__int64 *) &ft);
		return (DWORD) (i64 / 10000U);
	}

	
	ULARGE_INTEGER fileTime2ULARGE_INTEGER(FILETIME & ft){
		ULARGE_INTEGER largeinttime;
		largeinttime.LowPart=ft.dwLowDateTime;
		largeinttime.HighPart=ft.dwHighDateTime;

		return largeinttime;
	}
	
	DWORD substract2milliseconds(FILETIME & t1, FILETIME & t0){
		ULARGE_INTEGER aux;
		aux.QuadPart=(fileTime2ULARGE_INTEGER(t1).QuadPart - fileTime2ULARGE_INTEGER(t0).QuadPart)/10000U;

		return aux.LowPart ;
	}

#endif
public:
	timer() { 
		t0=0;
#ifdef SDK
		hProcess=OpenProcess(PROCESS_QUERY_INFORMATION,FALSE,GetCurrentProcessId());
#endif
	}

	void reset() { 
		t0=clock();

#ifdef SDK

		FILETIME ftCreation,
         ftExit;//,
         //ftKernel,
         //ftUser;//time since 1601 , 64 bits 100 nanosecond holds maximum 58500 years aprox, ok,no problem  

		GetProcessTimes(hProcess, &ftCreation, &ftExit, &kernelT0, &userT0);

		//dwUserT0 = fileTime2DWORD_seconds(ftUser);
		//dwKernelT0 = fileTime2DWORD_seconds(ftKernel);

		
#endif
		//r1 = times(&t);

	}

/*void reset2() { 
		t0=clock();

#ifdef SDK

		FILETIME ftCreation,
         ftExit,
         ftKernel,
         ftUser;//time since 1601 , 64 bits 100 nanosecond holds maximum 58500 years aprox, ok,no problem  

		GetProcessTimes(hProcess, &ftCreation, &ftExit, &ftKernel, &ftUser);

		dwUserT0 = fileTime2DWORD_milliseconds(ftUser);
		dwKernelT0 = fileTime2DWORD_milliseconds(ftKernel);

#endif
		//r1 = times(&t);

	}
*/
/*	double elapsed2(){
		r2 = times(&u);
           printf("user time=%f\ n",
                 ((float)(u.tms_utime-t.tms_utime))/(N*HZ));
           printf("system time=%f\ n",
                 ((float)(u.tms_stime-t.tms_stime))/(N*HZ));
           printf("real time=%f\ n",
                 ((float)(r2-r1))/(N*HZ));
	}*/

#ifdef SDK

	DWORD getUserTime(){
		FILETIME ftCreation,
         ftExit,
         ftKernel,
         ftUser;//time since 1601 , 64 bits 100 nanosecond holds maximum 58500 years aprox, ok,no problem  

		GetProcessTimes(hProcess, &ftCreation, &ftExit, &ftKernel, &ftUser);

		return substract2milliseconds(ftUser,userT0);
	}
/*	DWORD getUserTime2(){
		FILETIME ftCreation,
         ftExit,
         ftKernel,
         ftUser;//time since 1601 , 64 bits 100 nanosecond holds maximum 58500 years aprox, ok,no problem  

		GetProcessTimes(hProcess, &ftCreation, &ftExit, &ftKernel, &ftUser);

		return fileTime2DWORD_milliseconds(ftUser)-dwUserT0;
	}
*/

	void elapsed2(DWORD & user,DWORD & kernel){
		FILETIME ftCreation,
         ftExit,
         ftKernel,
         ftUser;//time since 1601 , 64 bits 100 nanosecond holds maximum 58500 years aprox, ok,no problem  

		GetProcessTimes(hProcess, &ftCreation, &ftExit, &ftKernel, &ftUser);
		
		//cerr<<"user1 "<<fileTime2DWORD_milliseconds(ftUser)-fileTime2DWORD_milliseconds(userT0)<<endl;
		//cerr<<"kernel1 "<<fileTime2DWORD_milliseconds(ftKernel)-fileTime2DWORD_milliseconds(kernelT0)<<endl;


		user=substract2milliseconds(ftUser,userT0);
		kernel=substract2milliseconds(ftKernel,kernelT0);

		//cerr<<"user2 "<<user<<endl;
		//cerr<<"kernel2 "<<kernel<<endl;

//		user = fileTime2DWORD_milliseconds(ftUser)-fileTime2DWORD_milliseconds(userT0);
//		kernel = fileTime2DWORD_milliseconds(ftKernel)-fileTime2DWORD_milliseconds(kernelT0);

		
	}

#else

#endif

	double elapsed() {

		return (double)(clock()-t0)/CLOCKS_PER_SEC;
	}
	

	void print(const char* s="", ostream& os=cout) {
		os << s << " elapsed: " << elapsed() << " s" << endl;

#ifdef SDK

		DWORD user,kernel;
		elapsed2(user,kernel);
		os << "User Time  : "<<user<<" s"<<endl;
		os << "Kernel Time: "<<kernel<<" s"<<endl;
		os << "Total Time : "<<user+kernel<<" s"<<endl;

#endif



	//	elapsed2();

	}
	void printreset(const char*s="") { print(s); reset(); }
};
#endif
