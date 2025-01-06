
sols := [fsolve(x*x-4, x)];
print(sols);
if nops(sols)>0 then

file := fopen("output.txt", WRITE);
for x in sols do
fprintf(file, "%f\n", x);
end do;
fclose(file);
end if;

