load /run/netsop/u/sop-nas2a/vol/home_abs/tdreyfus/projects/sbl/Applications/Space_filling_model_shelling_diagram_surface_encoding/demos/data/1vfb.pdb
select partnerA, (chain A or chain B) and not resn HOH and not hydrogen
disable partnerA
color blue, partnerA
hide lines, partnerA
show cartoon, partnerA
select partnerB, (chain C) and not resn HOH and not hydrogen
disable partnerB
color red, partnerB
hide lines, partnerB
show cartoon, partnerB
select InterfacialWater, id 3412 or id 3413 or id 3414 or id 3416 or id 3417 or id 3419 or id 3420 or id 3421 or id 3422 or id 3423 or id 3424 or id 3426 or id 3427 or id 3428 or id 3429 or id 3430 or id 3433 or id 3434 or id 3435 or id 3436 or id 3437 or id 3438 or id 3439 or id 3440 or id 3441 or id 3443 or id 3444 or id 3445 or id 3446 or id 3448 or id 3449 or id 3450 or id 3451 or id 3452 or id 3453 or id 3454 or id 3456 or id 3457 or id 3459
disable InterfacialWater
color gray, InterfacialWater
hide lines, InterfacialWater
show spheres, InterfacialWater
select ShellA0, id 1958
disable ShellA0
hide lines, ShellA0
show spheres, ShellA0
color green, ShellA0
select ShellA1, id 856
disable ShellA1
hide lines, ShellA1
show spheres, ShellA1
color tan, ShellA1
select ShellA2, id 2003 or id 1990 or id 1989 or id 1987 or id 1986 or id 474 or id 456 or id 284 or id 283 or id 281 or id 280 or id 278 or id 279
disable ShellA2
hide lines, ShellA2
show spheres, ShellA2
color green, ShellA2
select ShellA3, id 1992 or id 1991 or id 1983 or id 1980 or id 1979 or id 1977 or id 1975 or id 1974 or id 1962 or id 1950 or id 1497 or id 1292 or id 1287 or id 1286 or id 1282 or id 914 or id 911 or id 883 or id 882 or id 877 or id 876 or id 874 or id 871 or id 865 or id 855 or id 477 or id 476 or id 472 or id 471 or id 466 or id 459 or id 282 or id 252 or id 254
disable ShellA3
hide lines, ShellA3
show spheres, ShellA3
color cyan, ShellA3
select ShellA4, id 2007 or id 1966 or id 1963 or id 1940 or id 1542 or id 1521 or id 1520 or id 1519 or id 1505 or id 1502 or id 1499 or id 1296 or id 1293 or id 1276 or id 1275 or id 1258 or id 1246 or id 1243 or id 1240 or id 893 or id 885 or id 884 or id 872 or id 504 or id 503 or id 502 or id 495 or id 494 or id 463 or id 462 or id 269 or id 268 or id 258 or id 250 or id 235 or id 236
disable ShellA4
hide lines, ShellA4
show spheres, ShellA4
color purple, ShellA4
select ShellA5, id 2006 or id 1994 or id 1993 or id 1981 or id 1978 or id 1967 or id 1965 or id 1964 or id 1955 or id 1952 or id 1951 or id 1508 or id 1507 or id 1506 or id 1501 or id 1498 or id 1496 or id 1493 or id 1491 or id 1489 or id 1488 or id 1487 or id 1486 or id 1485 or id 1484 or id 1299 or id 1295 or id 1294 or id 1283 or id 1281 or id 1280 or id 1274 or id 1273 or id 894 or id 888 or id 881 or id 880 or id 875 or id 873 or id 475 or id 473 or id 470 or id 469 or id 461 or id 267 or id 266 or id 257 or id 255 or id 251 or id 253
disable ShellA5
hide lines, ShellA5
show spheres, ShellA5
color blue, ShellA5
select ShellB0, id 3320
disable ShellB0
hide lines, ShellB0
show spheres, ShellB0
color green, ShellB0
select ShellB1, id 3264
disable ShellB1
hide lines, ShellB1
show spheres, ShellB1
color tan, ShellB1
select ShellB2, id 2410
disable ShellB2
hide lines, ShellB2
show spheres, ShellB2
color tan, ShellB2
select ShellB3, id 3351 or id 3313 or id 3310 or id 3309 or id 3281 or id 3269 or id 2412 or id 2411 or id 2400 or id 2388 or id 2376 or id 2375 or id 2374 or id 2366 or id 2370
disable ShellB3
hide lines, ShellB3
show spheres, ShellB3
color green, ShellB3
select ShellB4, id 3353 or id 3319 or id 3318 or id 3317 or id 3316 or id 3312 or id 3304 or id 3289 or id 3284 or id 3283 or id 3282 or id 3273 or id 3270 or id 3211 or id 2398 or id 2395 or id 2391 or id 2387 or id 2383 or id 2379 or id 2378 or id 2377 or id 2367 or id 2365 or id 2349 or id 2350
disable ShellB4
hide lines, ShellB4
show spheres, ShellB4
color cyan, ShellB4
select ShellB5, id 3409 or id 3404 or id 3403 or id 3380 or id 3374 or id 3373 or id 3372 or id 3365 or id 3363 or id 3359 or id 3302 or id 3299 or id 3297 or id 3295 or id 3290 or id 3276 or id 3247 or id 3245 or id 3236 or id 3234 or id 3222 or id 3221 or id 3219 or id 3160 or id 3135 or id 3134 or id 3133 or id 3131 or id 3130 or id 3123 or id 3115 or id 2353 or id 2347 or id 2326 or id 2325 or id 2317 or id 2316 or id 2264 or id 2262 or id 2263
disable ShellB5
hide lines, ShellB5
show spheres, ShellB5
color purple, ShellB5
select ShellB6, id 3407 or id 3364 or id 3362 or id 3361 or id 3360 or id 3356 or id 3349 or id 3301 or id 3300 or id 3296 or id 3292 or id 3288 or id 3287 or id 3275 or id 3274 or id 3272 or id 3271 or id 3246 or id 3235 or id 3213 or id 3212 or id 3129 or id 3126 or id 3125 or id 3124 or id 2384 or id 2380 or id 2364 or id 2351 or id 2348 or id 2329 or id 2328 or id 2327 or id 2320 or id 2318 or id 2319
disable ShellB6
hide lines, ShellB6
show spheres, ShellB6
color blue, ShellB6
select CC, name C and element C
disable CC
alter CC, vdw=3.16
delete CC
select CAC, name CA and element C
disable CAC
alter CAC, vdw=3.27
delete CAC
select CBC, name CB and element C
disable CBC
alter CBC, vdw=3.27
delete CBC
select CDC, name CD and element C
disable CDC
alter CDC, vdw=3.16
delete CDC
select CD1C, name CD1 and element C
disable CD1C
alter CD1C, vdw=3.27
delete CD1C
select CD2C, name CD2 and element C
disable CD2C
alter CD2C, vdw=3.27
delete CD2C
select CEC, name CE and element C
disable CEC
alter CEC, vdw=3.27
delete CEC
select CE1C, name CE1 and element C
disable CE1C
alter CE1C, vdw=3.16
delete CE1C
select CE2C, name CE2 and element C
disable CE2C
alter CE2C, vdw=3.16
delete CE2C
select CE3C, name CE3 and element C
disable CE3C
alter CE3C, vdw=3.16
delete CE3C
select CGC, name CG and element C
disable CGC
alter CGC, vdw=3.16
delete CGC
select CG1C, name CG1 and element C
disable CG1C
alter CG1C, vdw=3.27
delete CG1C
select CG2C, name CG2 and element C
disable CG2C
alter CG2C, vdw=3.27
delete CG2C
select CH2C, name CH2 and element C
disable CH2C
alter CH2C, vdw=3.16
delete CH2C
select CZC, name CZ and element C
disable CZC
alter CZC, vdw=3.16
delete CZC
select CZ2C, name CZ2 and element C
disable CZ2C
alter CZ2C, vdw=3.16
delete CZ2C
select CZ3C, name CZ3 and element C
disable CZ3C
alter CZ3C, vdw=3.16
delete CZ3C
select NN, name N and element N
disable NN
alter NN, vdw=3.05
delete NN
select ND1N, name ND1 and element N
disable ND1N
alter ND1N, vdw=3.05
delete ND1N
select ND2N, name ND2 and element N
disable ND2N
alter ND2N, vdw=3.05
delete ND2N
select NEN, name NE and element N
disable NEN
alter NEN, vdw=2.9
delete NEN
select NE1N, name NE1 and element N
disable NE1N
alter NE1N, vdw=3.05
delete NE1N
select NE2N, name NE2 and element N
disable NE2N
alter NE2N, vdw=3.05
delete NE2N
select NH1N, name NH1 and element N
disable NH1N
alter NH1N, vdw=2.9
delete NH1N
select NH2N, name NH2 and element N
disable NH2N
alter NH2N, vdw=2.9
delete NH2N
select NZN, name NZ and element N
disable NZN
alter NZN, vdw=2.9
delete NZN
select OO, name O and element O
disable OO
alter OO, vdw=2.8
delete OO
select OD1O, name OD1 and element O
disable OD1O
alter OD1O, vdw=2.8
delete OD1O
select OD2O, name OD2 and element O
disable OD2O
alter OD2O, vdw=2.8
delete OD2O
select OE1O, name OE1 and element O
disable OE1O
alter OE1O, vdw=2.8
delete OE1O
select OE2O, name OE2 and element O
disable OE2O
alter OE2O, vdw=2.8
delete OE2O
select OGO, name OG and element O
disable OGO
alter OGO, vdw=2.8
delete OGO
select OG1O, name OG1 and element O
disable OG1O
alter OG1O, vdw=2.8
delete OG1O
select OHO, name OH and element O
disable OHO
alter OHO, vdw=2.8
delete OHO
select OXTO, name OXT and element O
disable OXTO
alter OXTO, vdw=2.8
delete OXTO
select SDS, name SD and element S
disable SDS
alter SDS, vdw=3.25
delete SDS
select SGS, name SG and element S
disable SGS
alter SGS, vdw=3.25
delete SGS
rebuild
