import pymol
from pymol.cgo import *

from pymol.vfont import plain

cgolist = None

cmd.load("/run/netsop/u/home-sam/home/rtetley/projects/proj-soft/sbl/Applications/FunChaT/demos/data/pdb/SFV-1RER.pdb")
cmd.load("/run/netsop/u/home-sam/home/rtetley/projects/proj-soft/sbl/Applications/FunChaT/demos/data/pdb/TBEV-1URZ.pdb")
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 1)"
else:
   selection = "(chain A and resid 1)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2)"
else:
   selection = "(chain A and resid 2)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 3)"
else:
   selection = "(chain A and resid 3)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 4)"
else:
   selection = "(chain A and resid 4)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5)"
else:
   selection = "(chain A and resid 5)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 6)"
else:
   selection = "(chain A and resid 6)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7)"
else:
   selection = "(chain A and resid 7)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8)"
else:
   selection = "(chain A and resid 8)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9)"
else:
   selection = "(chain A and resid 9)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10)"
else:
   selection = "(chain A and resid 10)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11)"
else:
   selection = "(chain A and resid 11)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 12)"
else:
   selection = "(chain A and resid 12)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 13)"
else:
   selection = "(chain A and resid 13)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14)"
else:
   selection = "(chain A and resid 14)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15)"
else:
   selection = "(chain A and resid 15)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16)"
else:
   selection = "(chain A and resid 16)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 17)"
else:
   selection = "(chain A and resid 17)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18)"
else:
   selection = "(chain A and resid 18)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 19)"
else:
   selection = "(chain A and resid 19)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20)"
else:
   selection = "(chain A and resid 20)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21)"
else:
   selection = "(chain A and resid 21)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 22)"
else:
   selection = "(chain A and resid 22)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23)"
else:
   selection = "(chain A and resid 23)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24)"
else:
   selection = "(chain A and resid 24)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25)"
else:
   selection = "(chain A and resid 25)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26)"
else:
   selection = "(chain A and resid 26)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 27)"
else:
   selection = "(chain A and resid 27)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28)"
else:
   selection = "(chain A and resid 28)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 29)"
else:
   selection = "(chain A and resid 29)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 30)"
else:
   selection = "(chain A and resid 30)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31)"
else:
   selection = "(chain A and resid 31)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32)"
else:
   selection = "(chain A and resid 32)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33)"
else:
   selection = "(chain A and resid 33)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34)"
else:
   selection = "(chain A and resid 34)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35)"
else:
   selection = "(chain A and resid 35)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36)"
else:
   selection = "(chain A and resid 36)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 37)"
else:
   selection = "(chain A and resid 37)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38)"
else:
   selection = "(chain A and resid 38)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39)"
else:
   selection = "(chain A and resid 39)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40)"
else:
   selection = "(chain A and resid 40)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41)"
else:
   selection = "(chain A and resid 41)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42)"
else:
   selection = "(chain A and resid 42)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 43)"
else:
   selection = "(chain A and resid 43)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44)"
else:
   selection = "(chain A and resid 44)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45)"
else:
   selection = "(chain A and resid 45)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46)"
else:
   selection = "(chain A and resid 46)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 47)"
else:
   selection = "(chain A and resid 47)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48)"
else:
   selection = "(chain A and resid 48)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49)"
else:
   selection = "(chain A and resid 49)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50)"
else:
   selection = "(chain A and resid 50)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51)"
else:
   selection = "(chain A and resid 51)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52)"
else:
   selection = "(chain A and resid 52)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53)"
else:
   selection = "(chain A and resid 53)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54)"
else:
   selection = "(chain A and resid 54)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55)"
else:
   selection = "(chain A and resid 55)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56)"
else:
   selection = "(chain A and resid 56)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 57)"
else:
   selection = "(chain A and resid 57)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 58)"
else:
   selection = "(chain A and resid 58)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59)"
else:
   selection = "(chain A and resid 59)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 60)"
else:
   selection = "(chain A and resid 60)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 61)"
else:
   selection = "(chain A and resid 61)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62)"
else:
   selection = "(chain A and resid 62)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 63)"
else:
   selection = "(chain A and resid 63)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64)"
else:
   selection = "(chain A and resid 64)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 65)"
else:
   selection = "(chain A and resid 65)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66)"
else:
   selection = "(chain A and resid 66)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 67)"
else:
   selection = "(chain A and resid 67)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68)"
else:
   selection = "(chain A and resid 68)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69)"
else:
   selection = "(chain A and resid 69)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 70)"
else:
   selection = "(chain A and resid 70)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71)"
else:
   selection = "(chain A and resid 71)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72)"
else:
   selection = "(chain A and resid 72)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 73)"
else:
   selection = "(chain A and resid 73)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 74)"
else:
   selection = "(chain A and resid 74)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75)"
else:
   selection = "(chain A and resid 75)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76)"
else:
   selection = "(chain A and resid 76)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77)"
else:
   selection = "(chain A and resid 77)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 78)"
else:
   selection = "(chain A and resid 78)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79)"
else:
   selection = "(chain A and resid 79)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 80)"
else:
   selection = "(chain A and resid 80)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81)"
else:
   selection = "(chain A and resid 81)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82)"
else:
   selection = "(chain A and resid 82)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 83)"
else:
   selection = "(chain A and resid 83)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 84)"
else:
   selection = "(chain A and resid 84)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85)"
else:
   selection = "(chain A and resid 85)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86)"
else:
   selection = "(chain A and resid 86)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 87)"
else:
   selection = "(chain A and resid 87)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 88)"
else:
   selection = "(chain A and resid 88)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 89)"
else:
   selection = "(chain A and resid 89)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 90)"
else:
   selection = "(chain A and resid 90)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91)"
else:
   selection = "(chain A and resid 91)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 92)"
else:
   selection = "(chain A and resid 92)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93)"
else:
   selection = "(chain A and resid 93)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 94)"
else:
   selection = "(chain A and resid 94)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95)"
else:
   selection = "(chain A and resid 95)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 96)"
else:
   selection = "(chain A and resid 96)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 97)"
else:
   selection = "(chain A and resid 97)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98)"
else:
   selection = "(chain A and resid 98)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99)"
else:
   selection = "(chain A and resid 99)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 100)"
else:
   selection = "(chain A and resid 100)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101)"
else:
   selection = "(chain A and resid 101)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 102)"
else:
   selection = "(chain A and resid 102)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103)"
else:
   selection = "(chain A and resid 103)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 104)"
else:
   selection = "(chain A and resid 104)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105)"
else:
   selection = "(chain A and resid 105)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 106)"
else:
   selection = "(chain A and resid 106)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 107)"
else:
   selection = "(chain A and resid 107)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108)"
else:
   selection = "(chain A and resid 108)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109)"
else:
   selection = "(chain A and resid 109)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110)"
else:
   selection = "(chain A and resid 110)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111)"
else:
   selection = "(chain A and resid 111)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 112)"
else:
   selection = "(chain A and resid 112)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113)"
else:
   selection = "(chain A and resid 113)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114)"
else:
   selection = "(chain A and resid 114)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 115)"
else:
   selection = "(chain A and resid 115)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 116)"
else:
   selection = "(chain A and resid 116)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 117)"
else:
   selection = "(chain A and resid 117)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118)"
else:
   selection = "(chain A and resid 118)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119)"
else:
   selection = "(chain A and resid 119)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 120)"
else:
   selection = "(chain A and resid 120)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121)"
else:
   selection = "(chain A and resid 121)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122)"
else:
   selection = "(chain A and resid 122)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 123)"
else:
   selection = "(chain A and resid 123)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 124)"
else:
   selection = "(chain A and resid 124)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 125)"
else:
   selection = "(chain A and resid 125)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126)"
else:
   selection = "(chain A and resid 126)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 127)"
else:
   selection = "(chain A and resid 127)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128)"
else:
   selection = "(chain A and resid 128)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129)"
else:
   selection = "(chain A and resid 129)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130)"
else:
   selection = "(chain A and resid 130)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 131)"
else:
   selection = "(chain A and resid 131)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132)"
else:
   selection = "(chain A and resid 132)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133)"
else:
   selection = "(chain A and resid 133)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134)"
else:
   selection = "(chain A and resid 134)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135)"
else:
   selection = "(chain A and resid 135)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136)"
else:
   selection = "(chain A and resid 136)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137)"
else:
   selection = "(chain A and resid 137)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 138)"
else:
   selection = "(chain A and resid 138)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139)"
else:
   selection = "(chain A and resid 139)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140)"
else:
   selection = "(chain A and resid 140)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141)"
else:
   selection = "(chain A and resid 141)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142)"
else:
   selection = "(chain A and resid 142)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143)"
else:
   selection = "(chain A and resid 143)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144)"
else:
   selection = "(chain A and resid 144)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145)"
else:
   selection = "(chain A and resid 145)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146)"
else:
   selection = "(chain A and resid 146)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 147)"
else:
   selection = "(chain A and resid 147)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 148)"
else:
   selection = "(chain A and resid 148)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149)"
else:
   selection = "(chain A and resid 149)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 150)"
else:
   selection = "(chain A and resid 150)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151)"
else:
   selection = "(chain A and resid 151)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152)"
else:
   selection = "(chain A and resid 152)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 153)"
else:
   selection = "(chain A and resid 153)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 154)"
else:
   selection = "(chain A and resid 154)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 155)"
else:
   selection = "(chain A and resid 155)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156)"
else:
   selection = "(chain A and resid 156)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 157)"
else:
   selection = "(chain A and resid 157)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 158)"
else:
   selection = "(chain A and resid 158)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 159)"
else:
   selection = "(chain A and resid 159)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160)"
else:
   selection = "(chain A and resid 160)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161)"
else:
   selection = "(chain A and resid 161)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162)"
else:
   selection = "(chain A and resid 162)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163)"
else:
   selection = "(chain A and resid 163)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164)"
else:
   selection = "(chain A and resid 164)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 165)"
else:
   selection = "(chain A and resid 165)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166)"
else:
   selection = "(chain A and resid 166)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 167)"
else:
   selection = "(chain A and resid 167)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 168)"
else:
   selection = "(chain A and resid 168)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 169)"
else:
   selection = "(chain A and resid 169)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170)"
else:
   selection = "(chain A and resid 170)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171)"
else:
   selection = "(chain A and resid 171)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172)"
else:
   selection = "(chain A and resid 172)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173)"
else:
   selection = "(chain A and resid 173)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174)"
else:
   selection = "(chain A and resid 174)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175)"
else:
   selection = "(chain A and resid 175)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176)"
else:
   selection = "(chain A and resid 176)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177)"
else:
   selection = "(chain A and resid 177)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178)"
else:
   selection = "(chain A and resid 178)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 179)"
else:
   selection = "(chain A and resid 179)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180)"
else:
   selection = "(chain A and resid 180)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181)"
else:
   selection = "(chain A and resid 181)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182)"
else:
   selection = "(chain A and resid 182)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183)"
else:
   selection = "(chain A and resid 183)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 184)"
else:
   selection = "(chain A and resid 184)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185)"
else:
   selection = "(chain A and resid 185)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 186)"
else:
   selection = "(chain A and resid 186)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187)"
else:
   selection = "(chain A and resid 187)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188)"
else:
   selection = "(chain A and resid 188)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189)"
else:
   selection = "(chain A and resid 189)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190)"
else:
   selection = "(chain A and resid 190)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 191)"
else:
   selection = "(chain A and resid 191)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192)"
else:
   selection = "(chain A and resid 192)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 193)"
else:
   selection = "(chain A and resid 193)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 194)"
else:
   selection = "(chain A and resid 194)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195)"
else:
   selection = "(chain A and resid 195)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196)"
else:
   selection = "(chain A and resid 196)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197)"
else:
   selection = "(chain A and resid 197)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198)"
else:
   selection = "(chain A and resid 198)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199)"
else:
   selection = "(chain A and resid 199)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200)"
else:
   selection = "(chain A and resid 200)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201)"
else:
   selection = "(chain A and resid 201)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202)"
else:
   selection = "(chain A and resid 202)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 203)"
else:
   selection = "(chain A and resid 203)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204)"
else:
   selection = "(chain A and resid 204)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 205)"
else:
   selection = "(chain A and resid 205)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 206)"
else:
   selection = "(chain A and resid 206)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 207)"
else:
   selection = "(chain A and resid 207)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 208)"
else:
   selection = "(chain A and resid 208)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209)"
else:
   selection = "(chain A and resid 209)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 210)"
else:
   selection = "(chain A and resid 210)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211)"
else:
   selection = "(chain A and resid 211)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212)"
else:
   selection = "(chain A and resid 212)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 213)"
else:
   selection = "(chain A and resid 213)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214)"
else:
   selection = "(chain A and resid 214)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 215)"
else:
   selection = "(chain A and resid 215)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216)"
else:
   selection = "(chain A and resid 216)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217)"
else:
   selection = "(chain A and resid 217)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218)"
else:
   selection = "(chain A and resid 218)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219)"
else:
   selection = "(chain A and resid 219)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220)"
else:
   selection = "(chain A and resid 220)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221)"
else:
   selection = "(chain A and resid 221)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222)"
else:
   selection = "(chain A and resid 222)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223)"
else:
   selection = "(chain A and resid 223)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224)"
else:
   selection = "(chain A and resid 224)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 225)"
else:
   selection = "(chain A and resid 225)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 226)"
else:
   selection = "(chain A and resid 226)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227)"
else:
   selection = "(chain A and resid 227)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228)"
else:
   selection = "(chain A and resid 228)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 229)"
else:
   selection = "(chain A and resid 229)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230)"
else:
   selection = "(chain A and resid 230)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 231)"
else:
   selection = "(chain A and resid 231)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 232)"
else:
   selection = "(chain A and resid 232)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233)"
else:
   selection = "(chain A and resid 233)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234)"
else:
   selection = "(chain A and resid 234)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235)"
else:
   selection = "(chain A and resid 235)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236)"
else:
   selection = "(chain A and resid 236)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237)"
else:
   selection = "(chain A and resid 237)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 238)"
else:
   selection = "(chain A and resid 238)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239)"
else:
   selection = "(chain A and resid 239)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 240)"
else:
   selection = "(chain A and resid 240)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241)"
else:
   selection = "(chain A and resid 241)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242)"
else:
   selection = "(chain A and resid 242)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243)"
else:
   selection = "(chain A and resid 243)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244)"
else:
   selection = "(chain A and resid 244)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 245)"
else:
   selection = "(chain A and resid 245)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 246)"
else:
   selection = "(chain A and resid 246)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247)"
else:
   selection = "(chain A and resid 247)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248)"
else:
   selection = "(chain A and resid 248)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 249)"
else:
   selection = "(chain A and resid 249)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250)"
else:
   selection = "(chain A and resid 250)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 251)"
else:
   selection = "(chain A and resid 251)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252)"
else:
   selection = "(chain A and resid 252)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253)"
else:
   selection = "(chain A and resid 253)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254)"
else:
   selection = "(chain A and resid 254)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255)"
else:
   selection = "(chain A and resid 255)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256)"
else:
   selection = "(chain A and resid 256)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257)"
else:
   selection = "(chain A and resid 257)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 258)"
else:
   selection = "(chain A and resid 258)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259)"
else:
   selection = "(chain A and resid 259)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260)"
else:
   selection = "(chain A and resid 260)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261)"
else:
   selection = "(chain A and resid 261)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 262)"
else:
   selection = "(chain A and resid 262)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263)"
else:
   selection = "(chain A and resid 263)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264)"
else:
   selection = "(chain A and resid 264)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265)"
else:
   selection = "(chain A and resid 265)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 266)"
else:
   selection = "(chain A and resid 266)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 267)"
else:
   selection = "(chain A and resid 267)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268)"
else:
   selection = "(chain A and resid 268)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269)"
else:
   selection = "(chain A and resid 269)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270)"
else:
   selection = "(chain A and resid 270)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 271)"
else:
   selection = "(chain A and resid 271)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272)"
else:
   selection = "(chain A and resid 272)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273)"
else:
   selection = "(chain A and resid 273)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 274)"
else:
   selection = "(chain A and resid 274)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275)"
else:
   selection = "(chain A and resid 275)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276)"
else:
   selection = "(chain A and resid 276)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 277)"
else:
   selection = "(chain A and resid 277)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 278)"
else:
   selection = "(chain A and resid 278)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279)"
else:
   selection = "(chain A and resid 279)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 280)"
else:
   selection = "(chain A and resid 280)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281)"
else:
   selection = "(chain A and resid 281)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282)"
else:
   selection = "(chain A and resid 282)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283)"
else:
   selection = "(chain A and resid 283)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284)"
else:
   selection = "(chain A and resid 284)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 285)"
else:
   selection = "(chain A and resid 285)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 286)"
else:
   selection = "(chain A and resid 286)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287)"
else:
   selection = "(chain A and resid 287)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288)"
else:
   selection = "(chain A and resid 288)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289)"
else:
   selection = "(chain A and resid 289)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290)"
else:
   selection = "(chain A and resid 290)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 291)"
else:
   selection = "(chain A and resid 291)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292)"
else:
   selection = "(chain A and resid 292)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 293)"
else:
   selection = "(chain A and resid 293)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294)"
else:
   selection = "(chain A and resid 294)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295)"
else:
   selection = "(chain A and resid 295)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 296)"
else:
   selection = "(chain A and resid 296)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 297)"
else:
   selection = "(chain A and resid 297)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 298)"
else:
   selection = "(chain A and resid 298)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299)"
else:
   selection = "(chain A and resid 299)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 300)"
else:
   selection = "(chain A and resid 300)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 301)"
else:
   selection = "(chain A and resid 301)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 302)"
else:
   selection = "(chain A and resid 302)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303)"
else:
   selection = "(chain A and resid 303)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304)"
else:
   selection = "(chain A and resid 304)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 305)"
else:
   selection = "(chain A and resid 305)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 306)"
else:
   selection = "(chain A and resid 306)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 307)"
else:
   selection = "(chain A and resid 307)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308)"
else:
   selection = "(chain A and resid 308)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 309)"
else:
   selection = "(chain A and resid 309)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 310)"
else:
   selection = "(chain A and resid 310)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311)"
else:
   selection = "(chain A and resid 311)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 312)"
else:
   selection = "(chain A and resid 312)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 313)"
else:
   selection = "(chain A and resid 313)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314)"
else:
   selection = "(chain A and resid 314)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315)"
else:
   selection = "(chain A and resid 315)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316)"
else:
   selection = "(chain A and resid 316)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 317)"
else:
   selection = "(chain A and resid 317)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 318)"
else:
   selection = "(chain A and resid 318)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319)"
else:
   selection = "(chain A and resid 319)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 320)"
else:
   selection = "(chain A and resid 320)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 321)"
else:
   selection = "(chain A and resid 321)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 322)"
else:
   selection = "(chain A and resid 322)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323)"
else:
   selection = "(chain A and resid 323)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 324)"
else:
   selection = "(chain A and resid 324)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325)"
else:
   selection = "(chain A and resid 325)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 326)"
else:
   selection = "(chain A and resid 326)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 327)"
else:
   selection = "(chain A and resid 327)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 328)"
else:
   selection = "(chain A and resid 328)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 329)"
else:
   selection = "(chain A and resid 329)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330)"
else:
   selection = "(chain A and resid 330)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 331)"
else:
   selection = "(chain A and resid 331)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 332)"
else:
   selection = "(chain A and resid 332)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 333)"
else:
   selection = "(chain A and resid 333)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 334)"
else:
   selection = "(chain A and resid 334)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335)"
else:
   selection = "(chain A and resid 335)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336)"
else:
   selection = "(chain A and resid 336)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 337)"
else:
   selection = "(chain A and resid 337)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338)"
else:
   selection = "(chain A and resid 338)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339)"
else:
   selection = "(chain A and resid 339)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340)"
else:
   selection = "(chain A and resid 340)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341)"
else:
   selection = "(chain A and resid 341)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 342)"
else:
   selection = "(chain A and resid 342)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343)"
else:
   selection = "(chain A and resid 343)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 344)"
else:
   selection = "(chain A and resid 344)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 345)"
else:
   selection = "(chain A and resid 345)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 346)"
else:
   selection = "(chain A and resid 346)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 347)"
else:
   selection = "(chain A and resid 347)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 348)"
else:
   selection = "(chain A and resid 348)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 349)"
else:
   selection = "(chain A and resid 349)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350)"
else:
   selection = "(chain A and resid 350)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 351)"
else:
   selection = "(chain A and resid 351)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352)"
else:
   selection = "(chain A and resid 352)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353)"
else:
   selection = "(chain A and resid 353)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 354)"
else:
   selection = "(chain A and resid 354)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 355)"
else:
   selection = "(chain A and resid 355)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356)"
else:
   selection = "(chain A and resid 356)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 357)"
else:
   selection = "(chain A and resid 357)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358)"
else:
   selection = "(chain A and resid 358)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359)"
else:
   selection = "(chain A and resid 359)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 360)"
else:
   selection = "(chain A and resid 360)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 361)"
else:
   selection = "(chain A and resid 361)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362)"
else:
   selection = "(chain A and resid 362)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 363)"
else:
   selection = "(chain A and resid 363)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364)"
else:
   selection = "(chain A and resid 364)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365)"
else:
   selection = "(chain A and resid 365)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 366)"
else:
   selection = "(chain A and resid 366)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 367)"
else:
   selection = "(chain A and resid 367)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368)"
else:
   selection = "(chain A and resid 368)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 369)"
else:
   selection = "(chain A and resid 369)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370)"
else:
   selection = "(chain A and resid 370)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371)"
else:
   selection = "(chain A and resid 371)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 372)"
else:
   selection = "(chain A and resid 372)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373)"
else:
   selection = "(chain A and resid 373)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 374)"
else:
   selection = "(chain A and resid 374)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375)"
else:
   selection = "(chain A and resid 375)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376)"
else:
   selection = "(chain A and resid 376)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 377)"
else:
   selection = "(chain A and resid 377)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 378)"
else:
   selection = "(chain A and resid 378)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379)"
else:
   selection = "(chain A and resid 379)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 380)"
else:
   selection = "(chain A and resid 380)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381)"
else:
   selection = "(chain A and resid 381)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 382)"
else:
   selection = "(chain A and resid 382)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 383)"
else:
   selection = "(chain A and resid 383)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384)"
else:
   selection = "(chain A and resid 384)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 385)"
else:
   selection = "(chain A and resid 385)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 386)"
else:
   selection = "(chain A and resid 386)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 387)"
else:
   selection = "(chain A and resid 387)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 388)"
else:
   selection = "(chain A and resid 388)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 389)"
else:
   selection = "(chain A and resid 389)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 390)"
else:
   selection = "(chain A and resid 390)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 391)"
else:
   selection = "(chain A and resid 391)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2)"
else:
   selection = "(chain A and resid 2)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 3)"
else:
   selection = "(chain A and resid 3)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 4)"
else:
   selection = "(chain A and resid 4)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5)"
else:
   selection = "(chain A and resid 5)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 6)"
else:
   selection = "(chain A and resid 6)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7)"
else:
   selection = "(chain A and resid 7)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8)"
else:
   selection = "(chain A and resid 8)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9)"
else:
   selection = "(chain A and resid 9)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10)"
else:
   selection = "(chain A and resid 10)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11)"
else:
   selection = "(chain A and resid 11)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 12)"
else:
   selection = "(chain A and resid 12)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 13)"
else:
   selection = "(chain A and resid 13)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14)"
else:
   selection = "(chain A and resid 14)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15)"
else:
   selection = "(chain A and resid 15)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16)"
else:
   selection = "(chain A and resid 16)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 17)"
else:
   selection = "(chain A and resid 17)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18)"
else:
   selection = "(chain A and resid 18)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 19)"
else:
   selection = "(chain A and resid 19)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20)"
else:
   selection = "(chain A and resid 20)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21)"
else:
   selection = "(chain A and resid 21)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 22)"
else:
   selection = "(chain A and resid 22)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23)"
else:
   selection = "(chain A and resid 23)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24)"
else:
   selection = "(chain A and resid 24)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25)"
else:
   selection = "(chain A and resid 25)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26)"
else:
   selection = "(chain A and resid 26)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 27)"
else:
   selection = "(chain A and resid 27)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28)"
else:
   selection = "(chain A and resid 28)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 29)"
else:
   selection = "(chain A and resid 29)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 30)"
else:
   selection = "(chain A and resid 30)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31)"
else:
   selection = "(chain A and resid 31)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32)"
else:
   selection = "(chain A and resid 32)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33)"
else:
   selection = "(chain A and resid 33)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34)"
else:
   selection = "(chain A and resid 34)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35)"
else:
   selection = "(chain A and resid 35)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36)"
else:
   selection = "(chain A and resid 36)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 37)"
else:
   selection = "(chain A and resid 37)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38)"
else:
   selection = "(chain A and resid 38)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39)"
else:
   selection = "(chain A and resid 39)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40)"
else:
   selection = "(chain A and resid 40)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41)"
else:
   selection = "(chain A and resid 41)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42)"
else:
   selection = "(chain A and resid 42)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 43)"
else:
   selection = "(chain A and resid 43)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44)"
else:
   selection = "(chain A and resid 44)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45)"
else:
   selection = "(chain A and resid 45)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46)"
else:
   selection = "(chain A and resid 46)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 47)"
else:
   selection = "(chain A and resid 47)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48)"
else:
   selection = "(chain A and resid 48)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49)"
else:
   selection = "(chain A and resid 49)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50)"
else:
   selection = "(chain A and resid 50)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51)"
else:
   selection = "(chain A and resid 51)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52)"
else:
   selection = "(chain A and resid 52)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53)"
else:
   selection = "(chain A and resid 53)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54)"
else:
   selection = "(chain A and resid 54)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55)"
else:
   selection = "(chain A and resid 55)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56)"
else:
   selection = "(chain A and resid 56)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 57)"
else:
   selection = "(chain A and resid 57)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 58)"
else:
   selection = "(chain A and resid 58)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59)"
else:
   selection = "(chain A and resid 59)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 60)"
else:
   selection = "(chain A and resid 60)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 61)"
else:
   selection = "(chain A and resid 61)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62)"
else:
   selection = "(chain A and resid 62)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 63)"
else:
   selection = "(chain A and resid 63)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64)"
else:
   selection = "(chain A and resid 64)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 65)"
else:
   selection = "(chain A and resid 65)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66)"
else:
   selection = "(chain A and resid 66)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 67)"
else:
   selection = "(chain A and resid 67)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68)"
else:
   selection = "(chain A and resid 68)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69)"
else:
   selection = "(chain A and resid 69)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 70)"
else:
   selection = "(chain A and resid 70)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71)"
else:
   selection = "(chain A and resid 71)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72)"
else:
   selection = "(chain A and resid 72)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 73)"
else:
   selection = "(chain A and resid 73)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 74)"
else:
   selection = "(chain A and resid 74)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75)"
else:
   selection = "(chain A and resid 75)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76)"
else:
   selection = "(chain A and resid 76)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77)"
else:
   selection = "(chain A and resid 77)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 78)"
else:
   selection = "(chain A and resid 78)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79)"
else:
   selection = "(chain A and resid 79)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 80)"
else:
   selection = "(chain A and resid 80)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81)"
else:
   selection = "(chain A and resid 81)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82)"
else:
   selection = "(chain A and resid 82)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 83)"
else:
   selection = "(chain A and resid 83)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 84)"
else:
   selection = "(chain A and resid 84)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85)"
else:
   selection = "(chain A and resid 85)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86)"
else:
   selection = "(chain A and resid 86)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 87)"
else:
   selection = "(chain A and resid 87)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 88)"
else:
   selection = "(chain A and resid 88)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 89)"
else:
   selection = "(chain A and resid 89)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 90)"
else:
   selection = "(chain A and resid 90)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91)"
else:
   selection = "(chain A and resid 91)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 92)"
else:
   selection = "(chain A and resid 92)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93)"
else:
   selection = "(chain A and resid 93)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 94)"
else:
   selection = "(chain A and resid 94)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95)"
else:
   selection = "(chain A and resid 95)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 96)"
else:
   selection = "(chain A and resid 96)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 97)"
else:
   selection = "(chain A and resid 97)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98)"
else:
   selection = "(chain A and resid 98)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99)"
else:
   selection = "(chain A and resid 99)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 100)"
else:
   selection = "(chain A and resid 100)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101)"
else:
   selection = "(chain A and resid 101)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 102)"
else:
   selection = "(chain A and resid 102)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103)"
else:
   selection = "(chain A and resid 103)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 104)"
else:
   selection = "(chain A and resid 104)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105)"
else:
   selection = "(chain A and resid 105)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 106)"
else:
   selection = "(chain A and resid 106)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 107)"
else:
   selection = "(chain A and resid 107)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108)"
else:
   selection = "(chain A and resid 108)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109)"
else:
   selection = "(chain A and resid 109)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110)"
else:
   selection = "(chain A and resid 110)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111)"
else:
   selection = "(chain A and resid 111)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 112)"
else:
   selection = "(chain A and resid 112)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113)"
else:
   selection = "(chain A and resid 113)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114)"
else:
   selection = "(chain A and resid 114)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 115)"
else:
   selection = "(chain A and resid 115)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 116)"
else:
   selection = "(chain A and resid 116)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 117)"
else:
   selection = "(chain A and resid 117)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118)"
else:
   selection = "(chain A and resid 118)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119)"
else:
   selection = "(chain A and resid 119)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 120)"
else:
   selection = "(chain A and resid 120)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121)"
else:
   selection = "(chain A and resid 121)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122)"
else:
   selection = "(chain A and resid 122)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 123)"
else:
   selection = "(chain A and resid 123)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 124)"
else:
   selection = "(chain A and resid 124)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 125)"
else:
   selection = "(chain A and resid 125)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126)"
else:
   selection = "(chain A and resid 126)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 127)"
else:
   selection = "(chain A and resid 127)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128)"
else:
   selection = "(chain A and resid 128)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129)"
else:
   selection = "(chain A and resid 129)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130)"
else:
   selection = "(chain A and resid 130)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 131)"
else:
   selection = "(chain A and resid 131)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132)"
else:
   selection = "(chain A and resid 132)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133)"
else:
   selection = "(chain A and resid 133)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134)"
else:
   selection = "(chain A and resid 134)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135)"
else:
   selection = "(chain A and resid 135)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136)"
else:
   selection = "(chain A and resid 136)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137)"
else:
   selection = "(chain A and resid 137)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 138)"
else:
   selection = "(chain A and resid 138)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139)"
else:
   selection = "(chain A and resid 139)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140)"
else:
   selection = "(chain A and resid 140)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141)"
else:
   selection = "(chain A and resid 141)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142)"
else:
   selection = "(chain A and resid 142)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143)"
else:
   selection = "(chain A and resid 143)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144)"
else:
   selection = "(chain A and resid 144)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145)"
else:
   selection = "(chain A and resid 145)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146)"
else:
   selection = "(chain A and resid 146)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 147)"
else:
   selection = "(chain A and resid 147)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160)"
else:
   selection = "(chain A and resid 160)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161)"
else:
   selection = "(chain A and resid 161)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162)"
else:
   selection = "(chain A and resid 162)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163)"
else:
   selection = "(chain A and resid 163)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164)"
else:
   selection = "(chain A and resid 164)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 165)"
else:
   selection = "(chain A and resid 165)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166)"
else:
   selection = "(chain A and resid 166)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 167)"
else:
   selection = "(chain A and resid 167)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 168)"
else:
   selection = "(chain A and resid 168)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 169)"
else:
   selection = "(chain A and resid 169)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170)"
else:
   selection = "(chain A and resid 170)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171)"
else:
   selection = "(chain A and resid 171)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172)"
else:
   selection = "(chain A and resid 172)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173)"
else:
   selection = "(chain A and resid 173)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174)"
else:
   selection = "(chain A and resid 174)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175)"
else:
   selection = "(chain A and resid 175)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176)"
else:
   selection = "(chain A and resid 176)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177)"
else:
   selection = "(chain A and resid 177)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178)"
else:
   selection = "(chain A and resid 178)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 179)"
else:
   selection = "(chain A and resid 179)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180)"
else:
   selection = "(chain A and resid 180)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181)"
else:
   selection = "(chain A and resid 181)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182)"
else:
   selection = "(chain A and resid 182)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183)"
else:
   selection = "(chain A and resid 183)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 184)"
else:
   selection = "(chain A and resid 184)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185)"
else:
   selection = "(chain A and resid 185)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 186)"
else:
   selection = "(chain A and resid 186)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187)"
else:
   selection = "(chain A and resid 187)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188)"
else:
   selection = "(chain A and resid 188)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189)"
else:
   selection = "(chain A and resid 189)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190)"
else:
   selection = "(chain A and resid 190)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 191)"
else:
   selection = "(chain A and resid 191)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192)"
else:
   selection = "(chain A and resid 192)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 193)"
else:
   selection = "(chain A and resid 193)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 194)"
else:
   selection = "(chain A and resid 194)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195)"
else:
   selection = "(chain A and resid 195)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196)"
else:
   selection = "(chain A and resid 196)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197)"
else:
   selection = "(chain A and resid 197)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198)"
else:
   selection = "(chain A and resid 198)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199)"
else:
   selection = "(chain A and resid 199)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200)"
else:
   selection = "(chain A and resid 200)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201)"
else:
   selection = "(chain A and resid 201)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202)"
else:
   selection = "(chain A and resid 202)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 203)"
else:
   selection = "(chain A and resid 203)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 210)"
else:
   selection = "(chain A and resid 210)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211)"
else:
   selection = "(chain A and resid 211)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212)"
else:
   selection = "(chain A and resid 212)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 213)"
else:
   selection = "(chain A and resid 213)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214)"
else:
   selection = "(chain A and resid 214)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 215)"
else:
   selection = "(chain A and resid 215)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216)"
else:
   selection = "(chain A and resid 216)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217)"
else:
   selection = "(chain A and resid 217)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218)"
else:
   selection = "(chain A and resid 218)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219)"
else:
   selection = "(chain A and resid 219)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220)"
else:
   selection = "(chain A and resid 220)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221)"
else:
   selection = "(chain A and resid 221)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222)"
else:
   selection = "(chain A and resid 222)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223)"
else:
   selection = "(chain A and resid 223)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224)"
else:
   selection = "(chain A and resid 224)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 225)"
else:
   selection = "(chain A and resid 225)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 226)"
else:
   selection = "(chain A and resid 226)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227)"
else:
   selection = "(chain A and resid 227)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228)"
else:
   selection = "(chain A and resid 228)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 229)"
else:
   selection = "(chain A and resid 229)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230)"
else:
   selection = "(chain A and resid 230)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 231)"
else:
   selection = "(chain A and resid 231)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 232)"
else:
   selection = "(chain A and resid 232)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233)"
else:
   selection = "(chain A and resid 233)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234)"
else:
   selection = "(chain A and resid 234)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235)"
else:
   selection = "(chain A and resid 235)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236)"
else:
   selection = "(chain A and resid 236)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237)"
else:
   selection = "(chain A and resid 237)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 238)"
else:
   selection = "(chain A and resid 238)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239)"
else:
   selection = "(chain A and resid 239)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 240)"
else:
   selection = "(chain A and resid 240)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241)"
else:
   selection = "(chain A and resid 241)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242)"
else:
   selection = "(chain A and resid 242)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243)"
else:
   selection = "(chain A and resid 243)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244)"
else:
   selection = "(chain A and resid 244)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 245)"
else:
   selection = "(chain A and resid 245)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 246)"
else:
   selection = "(chain A and resid 246)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247)"
else:
   selection = "(chain A and resid 247)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248)"
else:
   selection = "(chain A and resid 248)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 249)"
else:
   selection = "(chain A and resid 249)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250)"
else:
   selection = "(chain A and resid 250)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 251)"
else:
   selection = "(chain A and resid 251)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252)"
else:
   selection = "(chain A and resid 252)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253)"
else:
   selection = "(chain A and resid 253)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254)"
else:
   selection = "(chain A and resid 254)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255)"
else:
   selection = "(chain A and resid 255)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256)"
else:
   selection = "(chain A and resid 256)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257)"
else:
   selection = "(chain A and resid 257)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 258)"
else:
   selection = "(chain A and resid 258)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259)"
else:
   selection = "(chain A and resid 259)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260)"
else:
   selection = "(chain A and resid 260)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261)"
else:
   selection = "(chain A and resid 261)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 262)"
else:
   selection = "(chain A and resid 262)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263)"
else:
   selection = "(chain A and resid 263)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264)"
else:
   selection = "(chain A and resid 264)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265)"
else:
   selection = "(chain A and resid 265)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 266)"
else:
   selection = "(chain A and resid 266)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 267)"
else:
   selection = "(chain A and resid 267)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268)"
else:
   selection = "(chain A and resid 268)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269)"
else:
   selection = "(chain A and resid 269)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270)"
else:
   selection = "(chain A and resid 270)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 271)"
else:
   selection = "(chain A and resid 271)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272)"
else:
   selection = "(chain A and resid 272)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273)"
else:
   selection = "(chain A and resid 273)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 274)"
else:
   selection = "(chain A and resid 274)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275)"
else:
   selection = "(chain A and resid 275)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276)"
else:
   selection = "(chain A and resid 276)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 277)"
else:
   selection = "(chain A and resid 277)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 278)"
else:
   selection = "(chain A and resid 278)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279)"
else:
   selection = "(chain A and resid 279)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 280)"
else:
   selection = "(chain A and resid 280)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281)"
else:
   selection = "(chain A and resid 281)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282)"
else:
   selection = "(chain A and resid 282)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283)"
else:
   selection = "(chain A and resid 283)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284)"
else:
   selection = "(chain A and resid 284)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 285)"
else:
   selection = "(chain A and resid 285)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 286)"
else:
   selection = "(chain A and resid 286)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287)"
else:
   selection = "(chain A and resid 287)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288)"
else:
   selection = "(chain A and resid 288)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289)"
else:
   selection = "(chain A and resid 289)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290)"
else:
   selection = "(chain A and resid 290)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 291)"
else:
   selection = "(chain A and resid 291)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292)"
else:
   selection = "(chain A and resid 292)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 293)"
else:
   selection = "(chain A and resid 293)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294)"
else:
   selection = "(chain A and resid 294)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295)"
else:
   selection = "(chain A and resid 295)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 296)"
else:
   selection = "(chain A and resid 296)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 297)"
else:
   selection = "(chain A and resid 297)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 298)"
else:
   selection = "(chain A and resid 298)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299)"
else:
   selection = "(chain A and resid 299)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 300)"
else:
   selection = "(chain A and resid 300)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 301)"
else:
   selection = "(chain A and resid 301)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 302)"
else:
   selection = "(chain A and resid 302)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303)"
else:
   selection = "(chain A and resid 303)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304)"
else:
   selection = "(chain A and resid 304)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 305)"
else:
   selection = "(chain A and resid 305)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 306)"
else:
   selection = "(chain A and resid 306)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 307)"
else:
   selection = "(chain A and resid 307)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308)"
else:
   selection = "(chain A and resid 308)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 309)"
else:
   selection = "(chain A and resid 309)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 310)"
else:
   selection = "(chain A and resid 310)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311)"
else:
   selection = "(chain A and resid 311)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 312)"
else:
   selection = "(chain A and resid 312)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 313)"
else:
   selection = "(chain A and resid 313)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314)"
else:
   selection = "(chain A and resid 314)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315)"
else:
   selection = "(chain A and resid 315)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316)"
else:
   selection = "(chain A and resid 316)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 317)"
else:
   selection = "(chain A and resid 317)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 318)"
else:
   selection = "(chain A and resid 318)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319)"
else:
   selection = "(chain A and resid 319)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 320)"
else:
   selection = "(chain A and resid 320)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 321)"
else:
   selection = "(chain A and resid 321)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 322)"
else:
   selection = "(chain A and resid 322)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323)"
else:
   selection = "(chain A and resid 323)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 324)"
else:
   selection = "(chain A and resid 324)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325)"
else:
   selection = "(chain A and resid 325)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 326)"
else:
   selection = "(chain A and resid 326)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 327)"
else:
   selection = "(chain A and resid 327)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 328)"
else:
   selection = "(chain A and resid 328)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 329)"
else:
   selection = "(chain A and resid 329)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330)"
else:
   selection = "(chain A and resid 330)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 331)"
else:
   selection = "(chain A and resid 331)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 332)"
else:
   selection = "(chain A and resid 332)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 333)"
else:
   selection = "(chain A and resid 333)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 334)"
else:
   selection = "(chain A and resid 334)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335)"
else:
   selection = "(chain A and resid 335)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336)"
else:
   selection = "(chain A and resid 336)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 337)"
else:
   selection = "(chain A and resid 337)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338)"
else:
   selection = "(chain A and resid 338)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339)"
else:
   selection = "(chain A and resid 339)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340)"
else:
   selection = "(chain A and resid 340)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341)"
else:
   selection = "(chain A and resid 341)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 342)"
else:
   selection = "(chain A and resid 342)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343)"
else:
   selection = "(chain A and resid 343)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 344)"
else:
   selection = "(chain A and resid 344)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 345)"
else:
   selection = "(chain A and resid 345)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 346)"
else:
   selection = "(chain A and resid 346)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 347)"
else:
   selection = "(chain A and resid 347)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 348)"
else:
   selection = "(chain A and resid 348)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 349)"
else:
   selection = "(chain A and resid 349)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350)"
else:
   selection = "(chain A and resid 350)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 351)"
else:
   selection = "(chain A and resid 351)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352)"
else:
   selection = "(chain A and resid 352)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353)"
else:
   selection = "(chain A and resid 353)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 354)"
else:
   selection = "(chain A and resid 354)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 355)"
else:
   selection = "(chain A and resid 355)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356)"
else:
   selection = "(chain A and resid 356)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 357)"
else:
   selection = "(chain A and resid 357)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358)"
else:
   selection = "(chain A and resid 358)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359)"
else:
   selection = "(chain A and resid 359)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 360)"
else:
   selection = "(chain A and resid 360)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 361)"
else:
   selection = "(chain A and resid 361)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362)"
else:
   selection = "(chain A and resid 362)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 363)"
else:
   selection = "(chain A and resid 363)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364)"
else:
   selection = "(chain A and resid 364)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365)"
else:
   selection = "(chain A and resid 365)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 366)"
else:
   selection = "(chain A and resid 366)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 367)"
else:
   selection = "(chain A and resid 367)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368)"
else:
   selection = "(chain A and resid 368)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 369)"
else:
   selection = "(chain A and resid 369)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370)"
else:
   selection = "(chain A and resid 370)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371)"
else:
   selection = "(chain A and resid 371)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 372)"
else:
   selection = "(chain A and resid 372)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373)"
else:
   selection = "(chain A and resid 373)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 374)"
else:
   selection = "(chain A and resid 374)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375)"
else:
   selection = "(chain A and resid 375)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376)"
else:
   selection = "(chain A and resid 376)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 377)"
else:
   selection = "(chain A and resid 377)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 378)"
else:
   selection = "(chain A and resid 378)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379)"
else:
   selection = "(chain A and resid 379)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 380)"
else:
   selection = "(chain A and resid 380)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381)"
else:
   selection = "(chain A and resid 381)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 382)"
else:
   selection = "(chain A and resid 382)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 383)"
else:
   selection = "(chain A and resid 383)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384)"
else:
   selection = "(chain A and resid 384)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 385)"
else:
   selection = "(chain A and resid 385)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 386)"
else:
   selection = "(chain A and resid 386)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 387)"
else:
   selection = "(chain A and resid 387)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 388)"
else:
   selection = "(chain A and resid 388)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 389)"
else:
   selection = "(chain A and resid 389)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 390)"
else:
   selection = "(chain A and resid 390)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 391)"
else:
   selection = "(chain A and resid 391)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 392)"
else:
   selection = "(chain A and resid 392)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 393)"
else:
   selection = "(chain A and resid 393)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 394)"
else:
   selection = "(chain A and resid 394)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 395)"
else:
   selection = "(chain A and resid 395)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 396)"
else:
   selection = "(chain A and resid 396)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 397)"
else:
   selection = "(chain A and resid 397)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 398)"
else:
   selection = "(chain A and resid 398)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 399)"
else:
   selection = "(chain A and resid 399)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 400)"
else:
   selection = "(chain A and resid 400)"
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 401)"
else:
   selection = "(chain A and resid 401)"
cmd.select("sele" , "chain A and SFV-1RER or chain A and TBEV-1URZ")
cmd.remove("!sele")
cmd.remove("not (alt ''+A)")
cmd.alter("all", "alt=''")
cmd.select("alignment_atoms_A", "SFV-1RER///1+2+3+4+5+6+7+8+9+10+11+12+13+14+15+16+17+19+20+26+27+28+29+30+31+32+33+34+35+36+37+38+39+40+41+42+44+45+46+47+48+49+50+51+52+53+54+55+56+58+59+60+61+65+66+67+68+69+70+71+72+73+74+75+76+77+78+79+80+81+82+83+84+85+86+87+88+94+95+96+97+98+100+101+102+103+104+105+106+107+108+109+110+111+112+113+117+118+119+120+121+122+124+125+126+127+128+129+130+131+132+133+134+135+136+138+141+142+143+144+145+146+147+148+149+150+151+152+153+154+155+156+157+158+159+160+161+162+163+164+166+167+168+169+170+171+172+173+174+177+178+179+180+181+182+183+184+185+186+187+188+189+190+195+199+202+203+204+205+206+207+209+210+211+212+213+214+215+216+217+218+219+220+221+222+223+224+225+229+230+231+232+233+235+236+237+238+240+241+242+243+244+245+246+248+249+250+251+252+261+262+263+264+265+266+267+268+269+271+272+273+274+275+276+277+278+279+280+281+282+283+286+287+288+289+290+291+292+293+295+296+297+298+299+300+301+316+317+318+319+320+322+323+324+325+326+327+328+329+330+342+343+356+357+358+359+360+363+364+365+366+367+373+374+375+376+377+378+380+382+383+384+386/CA")
cmd.select("alignment_atoms_B", "TBEV-1URZ///17+18+19+20+21+22+23+24+25+26+28+29+30+31+32+33+34+35+36+37+38+39+40+41+42+43+44+45+46+47+48+49+50+51+53+54+55+56+57+58+59+60+62+63+64+65+66+68+69+70+71+72+73+74+78+79+80+81+82+85+86+87+90+91+92+93+94+95+96+97+98+99+100+101+102+103+104+105+106+107+108+109+110+111+112+113+114+115+116+117+118+119+120+121+122+123+124+126+127+128+129+130+131+133+134+136+137+138+139+140+141+142+143+144+145+146+147+160+161+162+163+164+165+166+169+170+171+172+173+174+175+176+177+178+180+181+182+183+184+185+186+187+188+189+190+191+192+194+197+198+200+201+202+203+211+212+213+214+215+216+218+221+222+223+224+225+226+227+228+229+230+231+232+233+234+235+236+238+239+240+242+243+244+245+246+247+248+249+250+251+252+253+254+255+256+257+258+259+260+263+264+265+266+267+268+270+271+272+273+274+275+276+279+280+281+282+283+284+285+286+287+288+289+290+291+292+293+294+295+296+297+298+299+300+301+302+304+305+306+307+308+311+312+313+314+315+316+317+329+330+331+332+333+366+367+368+369+370+371+372+373+374+375+376+377+378+379+380+381+382+383+384+385+388+389+390+391+392+393+394+395+400+401/CA")
cmd.select("motif_A", "SFV-1RER///1+2+3+4+5+6+7+8+9+10+11+12+13+14+15+16+17+19+20+26+27+28+29+30+31+32+33+34+35+36+37+38+39+40+41+42+44+45+46+47+48+49+50+51+52+53+54+55+56+58+59+60+61+65+66+67+68+69+70+71+72+73+74+75+76+77+78+79+80+81+82+83+84+85+86+87+88+94+95+96+97+98+100+101+102+103+104+105+106+107+108+109+110+111+112+113+117+118+119+120+121+122+124+125+126+127+128+129+130+131+132+133+134+135+136+138+141+142+143+144+145+146+147+148+149+150+151+152+153+154+155+156+157+158+159+160+161+162+163+164+166+167+168+169+170+171+172+173+174+177+178+179+180+181+182+183+184+185+186+187+188+189+190+195+199+202+203+204+205+206+207+209+210+211+212+213+214+215+216+217+218+219+220+221+222+223+224+225+229+230+231+232+233+235+236+237+238+240+241+242+243+244+245+246+248+249+250+251+252+261+262+263+264+265+266+267+268+269+271+272+273+274+275+276+277+278+279+280+281+282+283+286+287+288+289+290+291+292+293+295+296+297+298+299+300+301+316+317+318+319+320+322+323+324+325+326+327+328+329+330+342+343+356+357+358+359+360+363+364+365+366+367+373+374+375+376+377+378+380+382+383+384+386/")
cmd.select("motif_B", "TBEV-1URZ///17+18+19+20+21+22+23+24+25+26+28+29+30+31+32+33+34+35+36+37+38+39+40+41+42+43+44+45+46+47+48+49+50+51+53+54+55+56+57+58+59+60+62+63+64+65+66+68+69+70+71+72+73+74+78+79+80+81+82+85+86+87+90+91+92+93+94+95+96+97+98+99+100+101+102+103+104+105+106+107+108+109+110+111+112+113+114+115+116+117+118+119+120+121+122+123+124+126+127+128+129+130+131+133+134+136+137+138+139+140+141+142+143+144+145+146+147+160+161+162+163+164+165+166+169+170+171+172+173+174+175+176+177+178+180+181+182+183+184+185+186+187+188+189+190+191+192+194+197+198+200+201+202+203+211+212+213+214+215+216+218+221+222+223+224+225+226+227+228+229+230+231+232+233+234+235+236+238+239+240+242+243+244+245+246+247+248+249+250+251+252+253+254+255+256+257+258+259+260+263+264+265+266+267+268+270+271+272+273+274+275+276+279+280+281+282+283+284+285+286+287+288+289+290+291+292+293+294+295+296+297+298+299+300+301+302+304+305+306+307+308+311+312+313+314+315+316+317+329+330+331+332+333+366+367+368+369+370+371+372+373+374+375+376+377+378+379+380+381+382+383+384+385+388+389+390+391+392+393+394+395+400+401/")
cmd.pair_fit("alignment_atoms_A", "alignment_atoms_B")
cmd.hide("lines", "all")
cmd.show("cartoon", "all")
cmd.color("wheat","SFV-1RER")
cmd.color("grey","TBEV-1URZ")
cmd.color("ruby","alignment_atoms_A")
cmd.color("skyblue","alignment_atoms_B")
cmd.show("spheres","alignment_atoms_A")
cmd.show("spheres","alignment_atoms_B")
cmd.set("seq_view", "on")
