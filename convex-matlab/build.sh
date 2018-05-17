g++ main.cpp -I /user/achevall/home/projects/proj-soft/IRRAM/iRRAM-master/installed/include -L /user/achevall/home/projects/proj-soft/IRRAM/iRRAM-master/installed/lib -Wl,-rpath='${ORIGIN}' -liRRAM -o main.exe 
LD_LIBRARY_PATH=/user/achevall/home/projects/proj-soft/IRRAM/iRRAM-master/installed/lib
export LD_LIBRARY_PATH
./main.exe
