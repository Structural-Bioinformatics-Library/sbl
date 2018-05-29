import pymol
from pymol.cgo import *

from pymol.vfont import plain

cgolist = None

cmd.load("/run/netsop/u/home-sam/home/rtetley/projects/proj-soft/sbl/Applications/FunChaT/demos/data/pdb/SFV-1RER.pdb")
cmd.load("/run/netsop/u/home-sam/home/rtetley/projects/proj-soft/sbl/Applications/FunChaT/demos/data/pdb/TBEV-1URZ.pdb")
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name N)"
else:
   selection = "(chain A and resid 2 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name CA)"
else:
   selection = "(chain A and resid 2 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name C)"
else:
   selection = "(chain A and resid 2 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name O)"
else:
   selection = "(chain A and resid 2 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name CB)"
else:
   selection = "(chain A and resid 2 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name CG)"
else:
   selection = "(chain A and resid 2 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name CD)"
else:
   selection = "(chain A and resid 2 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name OE1)"
else:
   selection = "(chain A and resid 2 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 2 and name OE2)"
else:
   selection = "(chain A and resid 2 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 4 and name N)"
else:
   selection = "(chain A and resid 4 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 4 and name CA)"
else:
   selection = "(chain A and resid 4 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 4 and name C)"
else:
   selection = "(chain A and resid 4 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 4 and name O)"
else:
   selection = "(chain A and resid 4 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 4 and name CB)"
else:
   selection = "(chain A and resid 4 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 4 and name OG)"
else:
   selection = "(chain A and resid 4 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5 and name N)"
else:
   selection = "(chain A and resid 5 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5 and name CA)"
else:
   selection = "(chain A and resid 5 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5 and name C)"
else:
   selection = "(chain A and resid 5 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5 and name O)"
else:
   selection = "(chain A and resid 5 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5 and name CB)"
else:
   selection = "(chain A and resid 5 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5 and name OG1)"
else:
   selection = "(chain A and resid 5 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 5 and name CG2)"
else:
   selection = "(chain A and resid 5 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7 and name N)"
else:
   selection = "(chain A and resid 7 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7 and name CA)"
else:
   selection = "(chain A and resid 7 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7 and name C)"
else:
   selection = "(chain A and resid 7 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7 and name O)"
else:
   selection = "(chain A and resid 7 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7 and name CB)"
else:
   selection = "(chain A and resid 7 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7 and name CG)"
else:
   selection = "(chain A and resid 7 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7 and name SD)"
else:
   selection = "(chain A and resid 7 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 7 and name CE)"
else:
   selection = "(chain A and resid 7 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8 and name N)"
else:
   selection = "(chain A and resid 8 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8 and name CA)"
else:
   selection = "(chain A and resid 8 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8 and name C)"
else:
   selection = "(chain A and resid 8 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8 and name O)"
else:
   selection = "(chain A and resid 8 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8 and name CB)"
else:
   selection = "(chain A and resid 8 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8 and name CG)"
else:
   selection = "(chain A and resid 8 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 8 and name CD)"
else:
   selection = "(chain A and resid 8 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 12 and name N)"
else:
   selection = "(chain A and resid 12 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 12 and name CA)"
else:
   selection = "(chain A and resid 12 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 12 and name C)"
else:
   selection = "(chain A and resid 12 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 12 and name O)"
else:
   selection = "(chain A and resid 12 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14 and name N)"
else:
   selection = "(chain A and resid 14 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14 and name CA)"
else:
   selection = "(chain A and resid 14 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14 and name C)"
else:
   selection = "(chain A and resid 14 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14 and name O)"
else:
   selection = "(chain A and resid 14 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14 and name CB)"
else:
   selection = "(chain A and resid 14 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14 and name CG)"
else:
   selection = "(chain A and resid 14 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 14 and name CD)"
else:
   selection = "(chain A and resid 14 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name N)"
else:
   selection = "(chain A and resid 15 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name CA)"
else:
   selection = "(chain A and resid 15 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name C)"
else:
   selection = "(chain A and resid 15 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name O)"
else:
   selection = "(chain A and resid 15 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name CB)"
else:
   selection = "(chain A and resid 15 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name CG)"
else:
   selection = "(chain A and resid 15 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name CD1)"
else:
   selection = "(chain A and resid 15 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name CD2)"
else:
   selection = "(chain A and resid 15 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name CE1)"
else:
   selection = "(chain A and resid 15 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name CE2)"
else:
   selection = "(chain A and resid 15 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name CZ)"
else:
   selection = "(chain A and resid 15 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 15 and name OH)"
else:
   selection = "(chain A and resid 15 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name N)"
else:
   selection = "(chain A and resid 16 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name CA)"
else:
   selection = "(chain A and resid 16 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name C)"
else:
   selection = "(chain A and resid 16 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name O)"
else:
   selection = "(chain A and resid 16 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name CB)"
else:
   selection = "(chain A and resid 16 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name CG)"
else:
   selection = "(chain A and resid 16 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name CD)"
else:
   selection = "(chain A and resid 16 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name CE)"
else:
   selection = "(chain A and resid 16 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 16 and name NZ)"
else:
   selection = "(chain A and resid 16 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name N)"
else:
   selection = "(chain A and resid 26 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name CA)"
else:
   selection = "(chain A and resid 26 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name C)"
else:
   selection = "(chain A and resid 26 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name O)"
else:
   selection = "(chain A and resid 26 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name CB)"
else:
   selection = "(chain A and resid 26 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name CG)"
else:
   selection = "(chain A and resid 26 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name CD)"
else:
   selection = "(chain A and resid 26 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28 and name N)"
else:
   selection = "(chain A and resid 28 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28 and name CA)"
else:
   selection = "(chain A and resid 28 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28 and name C)"
else:
   selection = "(chain A and resid 28 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28 and name O)"
else:
   selection = "(chain A and resid 28 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28 and name CB)"
else:
   selection = "(chain A and resid 28 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28 and name OG1)"
else:
   selection = "(chain A and resid 28 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 28 and name CG2)"
else:
   selection = "(chain A and resid 28 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name N)"
else:
   selection = "(chain A and resid 33 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CA)"
else:
   selection = "(chain A and resid 33 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name C)"
else:
   selection = "(chain A and resid 33 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name O)"
else:
   selection = "(chain A and resid 33 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CB)"
else:
   selection = "(chain A and resid 33 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CG1)"
else:
   selection = "(chain A and resid 33 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CG2)"
else:
   selection = "(chain A and resid 33 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name N)"
else:
   selection = "(chain A and resid 35 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name CA)"
else:
   selection = "(chain A and resid 35 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name C)"
else:
   selection = "(chain A and resid 35 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name O)"
else:
   selection = "(chain A and resid 35 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name CB)"
else:
   selection = "(chain A and resid 35 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name CG)"
else:
   selection = "(chain A and resid 35 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name CD)"
else:
   selection = "(chain A and resid 35 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name OE1)"
else:
   selection = "(chain A and resid 35 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 35 and name OE2)"
else:
   selection = "(chain A and resid 35 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36 and name N)"
else:
   selection = "(chain A and resid 36 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36 and name CA)"
else:
   selection = "(chain A and resid 36 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36 and name C)"
else:
   selection = "(chain A and resid 36 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36 and name O)"
else:
   selection = "(chain A and resid 36 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36 and name CB)"
else:
   selection = "(chain A and resid 36 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36 and name OG1)"
else:
   selection = "(chain A and resid 36 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 36 and name CG2)"
else:
   selection = "(chain A and resid 36 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38 and name N)"
else:
   selection = "(chain A and resid 38 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38 and name CA)"
else:
   selection = "(chain A and resid 38 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38 and name C)"
else:
   selection = "(chain A and resid 38 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38 and name O)"
else:
   selection = "(chain A and resid 38 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38 and name CB)"
else:
   selection = "(chain A and resid 38 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38 and name CG)"
else:
   selection = "(chain A and resid 38 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38 and name CD1)"
else:
   selection = "(chain A and resid 38 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 38 and name CD2)"
else:
   selection = "(chain A and resid 38 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name N)"
else:
   selection = "(chain A and resid 39 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name CA)"
else:
   selection = "(chain A and resid 39 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name C)"
else:
   selection = "(chain A and resid 39 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name O)"
else:
   selection = "(chain A and resid 39 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name CB)"
else:
   selection = "(chain A and resid 39 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name CG)"
else:
   selection = "(chain A and resid 39 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name CD)"
else:
   selection = "(chain A and resid 39 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name OE1)"
else:
   selection = "(chain A and resid 39 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name OE2)"
else:
   selection = "(chain A and resid 39 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40 and name N)"
else:
   selection = "(chain A and resid 40 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40 and name CA)"
else:
   selection = "(chain A and resid 40 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40 and name C)"
else:
   selection = "(chain A and resid 40 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40 and name O)"
else:
   selection = "(chain A and resid 40 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40 and name CB)"
else:
   selection = "(chain A and resid 40 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40 and name CG)"
else:
   selection = "(chain A and resid 40 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 40 and name CD)"
else:
   selection = "(chain A and resid 40 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41 and name N)"
else:
   selection = "(chain A and resid 41 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41 and name CA)"
else:
   selection = "(chain A and resid 41 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41 and name C)"
else:
   selection = "(chain A and resid 41 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41 and name O)"
else:
   selection = "(chain A and resid 41 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41 and name CB)"
else:
   selection = "(chain A and resid 41 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41 and name OG1)"
else:
   selection = "(chain A and resid 41 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 41 and name CG2)"
else:
   selection = "(chain A and resid 41 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42 and name N)"
else:
   selection = "(chain A and resid 42 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42 and name CA)"
else:
   selection = "(chain A and resid 42 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42 and name C)"
else:
   selection = "(chain A and resid 42 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42 and name O)"
else:
   selection = "(chain A and resid 42 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42 and name CB)"
else:
   selection = "(chain A and resid 42 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42 and name CG)"
else:
   selection = "(chain A and resid 42 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42 and name CD1)"
else:
   selection = "(chain A and resid 42 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 42 and name CD2)"
else:
   selection = "(chain A and resid 42 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48 and name N)"
else:
   selection = "(chain A and resid 48 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48 and name CA)"
else:
   selection = "(chain A and resid 48 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48 and name C)"
else:
   selection = "(chain A and resid 48 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48 and name O)"
else:
   selection = "(chain A and resid 48 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48 and name CB)"
else:
   selection = "(chain A and resid 48 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48 and name OG1)"
else:
   selection = "(chain A and resid 48 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 48 and name CG2)"
else:
   selection = "(chain A and resid 48 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name N)"
else:
   selection = "(chain A and resid 50 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name CA)"
else:
   selection = "(chain A and resid 50 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name C)"
else:
   selection = "(chain A and resid 50 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name O)"
else:
   selection = "(chain A and resid 50 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name CB)"
else:
   selection = "(chain A and resid 50 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name CG)"
else:
   selection = "(chain A and resid 50 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name CD)"
else:
   selection = "(chain A and resid 50 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name OE1)"
else:
   selection = "(chain A and resid 50 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name OE2)"
else:
   selection = "(chain A and resid 50 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name N)"
else:
   selection = "(chain A and resid 51 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CA)"
else:
   selection = "(chain A and resid 51 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name C)"
else:
   selection = "(chain A and resid 51 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name O)"
else:
   selection = "(chain A and resid 51 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CB)"
else:
   selection = "(chain A and resid 51 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CG)"
else:
   selection = "(chain A and resid 51 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CD1)"
else:
   selection = "(chain A and resid 51 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CD2)"
else:
   selection = "(chain A and resid 51 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CE1)"
else:
   selection = "(chain A and resid 51 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CE2)"
else:
   selection = "(chain A and resid 51 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CZ)"
else:
   selection = "(chain A and resid 51 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name OH)"
else:
   selection = "(chain A and resid 51 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name N)"
else:
   selection = "(chain A and resid 52 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name CA)"
else:
   selection = "(chain A and resid 52 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name C)"
else:
   selection = "(chain A and resid 52 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name O)"
else:
   selection = "(chain A and resid 52 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name CB)"
else:
   selection = "(chain A and resid 52 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name CG)"
else:
   selection = "(chain A and resid 52 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name CD)"
else:
   selection = "(chain A and resid 52 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name CE)"
else:
   selection = "(chain A and resid 52 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 52 and name NZ)"
else:
   selection = "(chain A and resid 52 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name N)"
else:
   selection = "(chain A and resid 54 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name CA)"
else:
   selection = "(chain A and resid 54 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name C)"
else:
   selection = "(chain A and resid 54 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name O)"
else:
   selection = "(chain A and resid 54 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name CB)"
else:
   selection = "(chain A and resid 54 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name CG1)"
else:
   selection = "(chain A and resid 54 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name CG2)"
else:
   selection = "(chain A and resid 54 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55 and name N)"
else:
   selection = "(chain A and resid 55 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55 and name CA)"
else:
   selection = "(chain A and resid 55 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55 and name C)"
else:
   selection = "(chain A and resid 55 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55 and name O)"
else:
   selection = "(chain A and resid 55 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55 and name CB)"
else:
   selection = "(chain A and resid 55 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55 and name CG1)"
else:
   selection = "(chain A and resid 55 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 55 and name CG2)"
else:
   selection = "(chain A and resid 55 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56 and name N)"
else:
   selection = "(chain A and resid 56 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56 and name CA)"
else:
   selection = "(chain A and resid 56 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56 and name C)"
else:
   selection = "(chain A and resid 56 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56 and name O)"
else:
   selection = "(chain A and resid 56 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56 and name CB)"
else:
   selection = "(chain A and resid 56 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56 and name CG)"
else:
   selection = "(chain A and resid 56 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 56 and name CD)"
else:
   selection = "(chain A and resid 56 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name N)"
else:
   selection = "(chain A and resid 59 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CA)"
else:
   selection = "(chain A and resid 59 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name C)"
else:
   selection = "(chain A and resid 59 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name O)"
else:
   selection = "(chain A and resid 59 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CB)"
else:
   selection = "(chain A and resid 59 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CG)"
else:
   selection = "(chain A and resid 59 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CD1)"
else:
   selection = "(chain A and resid 59 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CD2)"
else:
   selection = "(chain A and resid 59 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CE1)"
else:
   selection = "(chain A and resid 59 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CE2)"
else:
   selection = "(chain A and resid 59 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CZ)"
else:
   selection = "(chain A and resid 59 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name OH)"
else:
   selection = "(chain A and resid 59 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name N)"
else:
   selection = "(chain A and resid 66 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name CA)"
else:
   selection = "(chain A and resid 66 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name C)"
else:
   selection = "(chain A and resid 66 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name O)"
else:
   selection = "(chain A and resid 66 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name CB)"
else:
   selection = "(chain A and resid 66 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name OG)"
else:
   selection = "(chain A and resid 66 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name N)"
else:
   selection = "(chain A and resid 69 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name CA)"
else:
   selection = "(chain A and resid 69 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name C)"
else:
   selection = "(chain A and resid 69 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name O)"
else:
   selection = "(chain A and resid 69 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name CB)"
else:
   selection = "(chain A and resid 69 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name OG)"
else:
   selection = "(chain A and resid 69 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name N)"
else:
   selection = "(chain A and resid 71 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name CA)"
else:
   selection = "(chain A and resid 71 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name C)"
else:
   selection = "(chain A and resid 71 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name O)"
else:
   selection = "(chain A and resid 71 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name CB)"
else:
   selection = "(chain A and resid 71 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name CG)"
else:
   selection = "(chain A and resid 71 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name CD)"
else:
   selection = "(chain A and resid 71 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name CE)"
else:
   selection = "(chain A and resid 71 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name NZ)"
else:
   selection = "(chain A and resid 71 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name N)"
else:
   selection = "(chain A and resid 72 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name CA)"
else:
   selection = "(chain A and resid 72 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name C)"
else:
   selection = "(chain A and resid 72 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name O)"
else:
   selection = "(chain A and resid 72 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name CB)"
else:
   selection = "(chain A and resid 72 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name CG)"
else:
   selection = "(chain A and resid 72 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name CD)"
else:
   selection = "(chain A and resid 72 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name OE1)"
else:
   selection = "(chain A and resid 72 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 72 and name OE2)"
else:
   selection = "(chain A and resid 72 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75 and name N)"
else:
   selection = "(chain A and resid 75 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75 and name CA)"
else:
   selection = "(chain A and resid 75 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75 and name C)"
else:
   selection = "(chain A and resid 75 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75 and name O)"
else:
   selection = "(chain A and resid 75 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75 and name CB)"
else:
   selection = "(chain A and resid 75 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75 and name CG)"
else:
   selection = "(chain A and resid 75 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75 and name OD1)"
else:
   selection = "(chain A and resid 75 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 75 and name OD2)"
else:
   selection = "(chain A and resid 75 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name N)"
else:
   selection = "(chain A and resid 76 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name CA)"
else:
   selection = "(chain A and resid 76 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name C)"
else:
   selection = "(chain A and resid 76 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name O)"
else:
   selection = "(chain A and resid 76 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name CB)"
else:
   selection = "(chain A and resid 76 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name CG)"
else:
   selection = "(chain A and resid 76 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name CD1)"
else:
   selection = "(chain A and resid 76 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name CD2)"
else:
   selection = "(chain A and resid 76 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name CE1)"
else:
   selection = "(chain A and resid 76 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name CE2)"
else:
   selection = "(chain A and resid 76 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name CZ)"
else:
   selection = "(chain A and resid 76 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 76 and name OH)"
else:
   selection = "(chain A and resid 76 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name N)"
else:
   selection = "(chain A and resid 77 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name CA)"
else:
   selection = "(chain A and resid 77 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name C)"
else:
   selection = "(chain A and resid 77 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name O)"
else:
   selection = "(chain A and resid 77 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name CB)"
else:
   selection = "(chain A and resid 77 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name CG)"
else:
   selection = "(chain A and resid 77 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name CD)"
else:
   selection = "(chain A and resid 77 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name OE1)"
else:
   selection = "(chain A and resid 77 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 77 and name NE2)"
else:
   selection = "(chain A and resid 77 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name N)"
else:
   selection = "(chain A and resid 79 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name CA)"
else:
   selection = "(chain A and resid 79 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name C)"
else:
   selection = "(chain A and resid 79 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name O)"
else:
   selection = "(chain A and resid 79 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name CB)"
else:
   selection = "(chain A and resid 79 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name CG)"
else:
   selection = "(chain A and resid 79 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name CD)"
else:
   selection = "(chain A and resid 79 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name CE)"
else:
   selection = "(chain A and resid 79 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 79 and name NZ)"
else:
   selection = "(chain A and resid 79 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name N)"
else:
   selection = "(chain A and resid 81 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CA)"
else:
   selection = "(chain A and resid 81 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name C)"
else:
   selection = "(chain A and resid 81 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name O)"
else:
   selection = "(chain A and resid 81 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CB)"
else:
   selection = "(chain A and resid 81 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CG)"
else:
   selection = "(chain A and resid 81 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CD1)"
else:
   selection = "(chain A and resid 81 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CD2)"
else:
   selection = "(chain A and resid 81 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CE1)"
else:
   selection = "(chain A and resid 81 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CE2)"
else:
   selection = "(chain A and resid 81 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CZ)"
else:
   selection = "(chain A and resid 81 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name OH)"
else:
   selection = "(chain A and resid 81 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82 and name N)"
else:
   selection = "(chain A and resid 82 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82 and name CA)"
else:
   selection = "(chain A and resid 82 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82 and name C)"
else:
   selection = "(chain A and resid 82 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82 and name O)"
else:
   selection = "(chain A and resid 82 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82 and name CB)"
else:
   selection = "(chain A and resid 82 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82 and name OG1)"
else:
   selection = "(chain A and resid 82 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 82 and name CG2)"
else:
   selection = "(chain A and resid 82 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 83 and name N)"
else:
   selection = "(chain A and resid 83 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 83 and name CA)"
else:
   selection = "(chain A and resid 83 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 83 and name C)"
else:
   selection = "(chain A and resid 83 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 83 and name O)"
else:
   selection = "(chain A and resid 83 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101 and name N)"
else:
   selection = "(chain A and resid 101 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101 and name CA)"
else:
   selection = "(chain A and resid 101 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101 and name C)"
else:
   selection = "(chain A and resid 101 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101 and name O)"
else:
   selection = "(chain A and resid 101 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101 and name CB)"
else:
   selection = "(chain A and resid 101 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101 and name OG1)"
else:
   selection = "(chain A and resid 101 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 101 and name CG2)"
else:
   selection = "(chain A and resid 101 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103 and name N)"
else:
   selection = "(chain A and resid 103 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103 and name CA)"
else:
   selection = "(chain A and resid 103 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103 and name C)"
else:
   selection = "(chain A and resid 103 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103 and name O)"
else:
   selection = "(chain A and resid 103 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103 and name CB)"
else:
   selection = "(chain A and resid 103 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103 and name CG)"
else:
   selection = "(chain A and resid 103 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103 and name CD1)"
else:
   selection = "(chain A and resid 103 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 103 and name CD2)"
else:
   selection = "(chain A and resid 103 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 104 and name N)"
else:
   selection = "(chain A and resid 104 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 104 and name CA)"
else:
   selection = "(chain A and resid 104 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 104 and name C)"
else:
   selection = "(chain A and resid 104 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 104 and name O)"
else:
   selection = "(chain A and resid 104 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 104 and name CB)"
else:
   selection = "(chain A and resid 104 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 104 and name OG)"
else:
   selection = "(chain A and resid 104 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name N)"
else:
   selection = "(chain A and resid 105 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name CA)"
else:
   selection = "(chain A and resid 105 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name C)"
else:
   selection = "(chain A and resid 105 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name O)"
else:
   selection = "(chain A and resid 105 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name CB)"
else:
   selection = "(chain A and resid 105 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name CG)"
else:
   selection = "(chain A and resid 105 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name CD)"
else:
   selection = "(chain A and resid 105 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name OE1)"
else:
   selection = "(chain A and resid 105 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 105 and name OE2)"
else:
   selection = "(chain A and resid 105 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name N)"
else:
   selection = "(chain A and resid 108 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CA)"
else:
   selection = "(chain A and resid 108 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name C)"
else:
   selection = "(chain A and resid 108 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name O)"
else:
   selection = "(chain A and resid 108 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CB)"
else:
   selection = "(chain A and resid 108 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CG1)"
else:
   selection = "(chain A and resid 108 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CG2)"
else:
   selection = "(chain A and resid 108 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109 and name N)"
else:
   selection = "(chain A and resid 109 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109 and name CA)"
else:
   selection = "(chain A and resid 109 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109 and name C)"
else:
   selection = "(chain A and resid 109 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109 and name O)"
else:
   selection = "(chain A and resid 109 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109 and name CB)"
else:
   selection = "(chain A and resid 109 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109 and name CG)"
else:
   selection = "(chain A and resid 109 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109 and name OD1)"
else:
   selection = "(chain A and resid 109 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 109 and name OD2)"
else:
   selection = "(chain A and resid 109 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name N)"
else:
   selection = "(chain A and resid 110 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name CA)"
else:
   selection = "(chain A and resid 110 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name C)"
else:
   selection = "(chain A and resid 110 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name O)"
else:
   selection = "(chain A and resid 110 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name CB)"
else:
   selection = "(chain A and resid 110 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name CG)"
else:
   selection = "(chain A and resid 110 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name CD)"
else:
   selection = "(chain A and resid 110 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name NE)"
else:
   selection = "(chain A and resid 110 and name NE)"
pymol.cmd.select('sele', "element N and name NE ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name CZ)"
else:
   selection = "(chain A and resid 110 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name NH1)"
else:
   selection = "(chain A and resid 110 and name NH1)"
pymol.cmd.select('sele', "element N and name NH1 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 110 and name NH2)"
else:
   selection = "(chain A and resid 110 and name NH2)"
pymol.cmd.select('sele', "element N and name NH2 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name N)"
else:
   selection = "(chain A and resid 111 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name CA)"
else:
   selection = "(chain A and resid 111 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name C)"
else:
   selection = "(chain A and resid 111 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name O)"
else:
   selection = "(chain A and resid 111 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name CB)"
else:
   selection = "(chain A and resid 111 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name OG)"
else:
   selection = "(chain A and resid 111 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name N)"
else:
   selection = "(chain A and resid 118 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CA)"
else:
   selection = "(chain A and resid 118 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name C)"
else:
   selection = "(chain A and resid 118 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name O)"
else:
   selection = "(chain A and resid 118 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CB)"
else:
   selection = "(chain A and resid 118 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CG)"
else:
   selection = "(chain A and resid 118 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name ND1)"
else:
   selection = "(chain A and resid 118 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CD2)"
else:
   selection = "(chain A and resid 118 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CE1)"
else:
   selection = "(chain A and resid 118 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name NE2)"
else:
   selection = "(chain A and resid 118 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name N)"
else:
   selection = "(chain A and resid 119 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name CA)"
else:
   selection = "(chain A and resid 119 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name C)"
else:
   selection = "(chain A and resid 119 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name O)"
else:
   selection = "(chain A and resid 119 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name CB)"
else:
   selection = "(chain A and resid 119 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name N)"
else:
   selection = "(chain A and resid 121 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name CA)"
else:
   selection = "(chain A and resid 121 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name C)"
else:
   selection = "(chain A and resid 121 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name O)"
else:
   selection = "(chain A and resid 121 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name CB)"
else:
   selection = "(chain A and resid 121 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name N)"
else:
   selection = "(chain A and resid 122 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name CA)"
else:
   selection = "(chain A and resid 122 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name C)"
else:
   selection = "(chain A and resid 122 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name O)"
else:
   selection = "(chain A and resid 122 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name CB)"
else:
   selection = "(chain A and resid 122 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name CG)"
else:
   selection = "(chain A and resid 122 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name CD1)"
else:
   selection = "(chain A and resid 122 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name CD2)"
else:
   selection = "(chain A and resid 122 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name CE1)"
else:
   selection = "(chain A and resid 122 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name CE2)"
else:
   selection = "(chain A and resid 122 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name CZ)"
else:
   selection = "(chain A and resid 122 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 122 and name OH)"
else:
   selection = "(chain A and resid 122 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name N)"
else:
   selection = "(chain A and resid 126 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name CA)"
else:
   selection = "(chain A and resid 126 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name C)"
else:
   selection = "(chain A and resid 126 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name O)"
else:
   selection = "(chain A and resid 126 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name CB)"
else:
   selection = "(chain A and resid 126 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name OG1)"
else:
   selection = "(chain A and resid 126 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name CG2)"
else:
   selection = "(chain A and resid 126 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name N)"
else:
   selection = "(chain A and resid 128 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name CA)"
else:
   selection = "(chain A and resid 128 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name C)"
else:
   selection = "(chain A and resid 128 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name O)"
else:
   selection = "(chain A and resid 128 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name CB)"
else:
   selection = "(chain A and resid 128 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name OG)"
else:
   selection = "(chain A and resid 128 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name N)"
else:
   selection = "(chain A and resid 130 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CA)"
else:
   selection = "(chain A and resid 130 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name C)"
else:
   selection = "(chain A and resid 130 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name O)"
else:
   selection = "(chain A and resid 130 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CB)"
else:
   selection = "(chain A and resid 130 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CG)"
else:
   selection = "(chain A and resid 130 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CD)"
else:
   selection = "(chain A and resid 130 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CE)"
else:
   selection = "(chain A and resid 130 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name NZ)"
else:
   selection = "(chain A and resid 130 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 131 and name N)"
else:
   selection = "(chain A and resid 131 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 131 and name CA)"
else:
   selection = "(chain A and resid 131 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 131 and name C)"
else:
   selection = "(chain A and resid 131 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 131 and name O)"
else:
   selection = "(chain A and resid 131 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 131 and name CB)"
else:
   selection = "(chain A and resid 131 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name N)"
else:
   selection = "(chain A and resid 132 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name CA)"
else:
   selection = "(chain A and resid 132 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name C)"
else:
   selection = "(chain A and resid 132 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name O)"
else:
   selection = "(chain A and resid 132 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name CB)"
else:
   selection = "(chain A and resid 132 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name CG)"
else:
   selection = "(chain A and resid 132 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name CD)"
else:
   selection = "(chain A and resid 132 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name CE)"
else:
   selection = "(chain A and resid 132 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 132 and name NZ)"
else:
   selection = "(chain A and resid 132 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133 and name N)"
else:
   selection = "(chain A and resid 133 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133 and name CA)"
else:
   selection = "(chain A and resid 133 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133 and name C)"
else:
   selection = "(chain A and resid 133 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133 and name O)"
else:
   selection = "(chain A and resid 133 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133 and name CB)"
else:
   selection = "(chain A and resid 133 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133 and name CG1)"
else:
   selection = "(chain A and resid 133 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 133 and name CG2)"
else:
   selection = "(chain A and resid 133 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name N)"
else:
   selection = "(chain A and resid 134 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name CA)"
else:
   selection = "(chain A and resid 134 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name C)"
else:
   selection = "(chain A and resid 134 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name O)"
else:
   selection = "(chain A and resid 134 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name CB)"
else:
   selection = "(chain A and resid 134 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name CG)"
else:
   selection = "(chain A and resid 134 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name CD)"
else:
   selection = "(chain A and resid 134 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name NE)"
else:
   selection = "(chain A and resid 134 and name NE)"
pymol.cmd.select('sele', "element N and name NE ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name CZ)"
else:
   selection = "(chain A and resid 134 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name NH1)"
else:
   selection = "(chain A and resid 134 and name NH1)"
pymol.cmd.select('sele', "element N and name NH1 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name NH2)"
else:
   selection = "(chain A and resid 134 and name NH2)"
pymol.cmd.select('sele', "element N and name NH2 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name N)"
else:
   selection = "(chain A and resid 136 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name CA)"
else:
   selection = "(chain A and resid 136 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name C)"
else:
   selection = "(chain A and resid 136 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name O)"
else:
   selection = "(chain A and resid 136 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name CB)"
else:
   selection = "(chain A and resid 136 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name CG)"
else:
   selection = "(chain A and resid 136 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name SD)"
else:
   selection = "(chain A and resid 136 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name CE)"
else:
   selection = "(chain A and resid 136 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name N)"
else:
   selection = "(chain A and resid 143 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name CA)"
else:
   selection = "(chain A and resid 143 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name C)"
else:
   selection = "(chain A and resid 143 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name O)"
else:
   selection = "(chain A and resid 143 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name CB)"
else:
   selection = "(chain A and resid 143 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name OG1)"
else:
   selection = "(chain A and resid 143 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name CG2)"
else:
   selection = "(chain A and resid 143 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name N)"
else:
   selection = "(chain A and resid 145 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name CA)"
else:
   selection = "(chain A and resid 145 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name C)"
else:
   selection = "(chain A and resid 145 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name O)"
else:
   selection = "(chain A and resid 145 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name CB)"
else:
   selection = "(chain A and resid 145 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name CG)"
else:
   selection = "(chain A and resid 145 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name OD1)"
else:
   selection = "(chain A and resid 145 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name OD2)"
else:
   selection = "(chain A and resid 145 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146 and name N)"
else:
   selection = "(chain A and resid 146 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146 and name CA)"
else:
   selection = "(chain A and resid 146 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146 and name C)"
else:
   selection = "(chain A and resid 146 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146 and name O)"
else:
   selection = "(chain A and resid 146 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146 and name CB)"
else:
   selection = "(chain A and resid 146 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146 and name CG1)"
else:
   selection = "(chain A and resid 146 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 146 and name CG2)"
else:
   selection = "(chain A and resid 146 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 148 and name N)"
else:
   selection = "(chain A and resid 148 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 148 and name CA)"
else:
   selection = "(chain A and resid 148 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 148 and name C)"
else:
   selection = "(chain A and resid 148 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 148 and name O)"
else:
   selection = "(chain A and resid 148 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 148 and name CB)"
else:
   selection = "(chain A and resid 148 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 148 and name CG1)"
else:
   selection = "(chain A and resid 148 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 148 and name CG2)"
else:
   selection = "(chain A and resid 148 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149 and name N)"
else:
   selection = "(chain A and resid 149 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149 and name CA)"
else:
   selection = "(chain A and resid 149 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149 and name C)"
else:
   selection = "(chain A and resid 149 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149 and name O)"
else:
   selection = "(chain A and resid 149 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149 and name CB)"
else:
   selection = "(chain A and resid 149 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149 and name CG)"
else:
   selection = "(chain A and resid 149 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149 and name OD1)"
else:
   selection = "(chain A and resid 149 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 149 and name ND2)"
else:
   selection = "(chain A and resid 149 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 150 and name N)"
else:
   selection = "(chain A and resid 150 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 150 and name CA)"
else:
   selection = "(chain A and resid 150 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 150 and name C)"
else:
   selection = "(chain A and resid 150 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 150 and name O)"
else:
   selection = "(chain A and resid 150 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151 and name N)"
else:
   selection = "(chain A and resid 151 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151 and name CA)"
else:
   selection = "(chain A and resid 151 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151 and name C)"
else:
   selection = "(chain A and resid 151 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151 and name O)"
else:
   selection = "(chain A and resid 151 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151 and name CB)"
else:
   selection = "(chain A and resid 151 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151 and name CG)"
else:
   selection = "(chain A and resid 151 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151 and name OD1)"
else:
   selection = "(chain A and resid 151 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 151 and name OD2)"
else:
   selection = "(chain A and resid 151 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name N)"
else:
   selection = "(chain A and resid 152 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name CA)"
else:
   selection = "(chain A and resid 152 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name C)"
else:
   selection = "(chain A and resid 152 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name O)"
else:
   selection = "(chain A and resid 152 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name CB)"
else:
   selection = "(chain A and resid 152 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name CG)"
else:
   selection = "(chain A and resid 152 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name ND1)"
else:
   selection = "(chain A and resid 152 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name CD2)"
else:
   selection = "(chain A and resid 152 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name CE1)"
else:
   selection = "(chain A and resid 152 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 152 and name NE2)"
else:
   selection = "(chain A and resid 152 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 153 and name N)"
else:
   selection = "(chain A and resid 153 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 153 and name CA)"
else:
   selection = "(chain A and resid 153 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 153 and name C)"
else:
   selection = "(chain A and resid 153 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 153 and name O)"
else:
   selection = "(chain A and resid 153 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 153 and name CB)"
else:
   selection = "(chain A and resid 153 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156 and name N)"
else:
   selection = "(chain A and resid 156 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156 and name CA)"
else:
   selection = "(chain A and resid 156 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156 and name C)"
else:
   selection = "(chain A and resid 156 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156 and name O)"
else:
   selection = "(chain A and resid 156 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156 and name CB)"
else:
   selection = "(chain A and resid 156 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156 and name CG1)"
else:
   selection = "(chain A and resid 156 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156 and name CG2)"
else:
   selection = "(chain A and resid 156 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 156 and name CD1)"
else:
   selection = "(chain A and resid 156 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 157 and name N)"
else:
   selection = "(chain A and resid 157 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 157 and name CA)"
else:
   selection = "(chain A and resid 157 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 157 and name C)"
else:
   selection = "(chain A and resid 157 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 157 and name O)"
else:
   selection = "(chain A and resid 157 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 159 and name N)"
else:
   selection = "(chain A and resid 159 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 159 and name CA)"
else:
   selection = "(chain A and resid 159 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 159 and name C)"
else:
   selection = "(chain A and resid 159 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 159 and name O)"
else:
   selection = "(chain A and resid 159 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 159 and name CB)"
else:
   selection = "(chain A and resid 159 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 159 and name OG1)"
else:
   selection = "(chain A and resid 159 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 159 and name CG2)"
else:
   selection = "(chain A and resid 159 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name N)"
else:
   selection = "(chain A and resid 160 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name CA)"
else:
   selection = "(chain A and resid 160 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name C)"
else:
   selection = "(chain A and resid 160 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name O)"
else:
   selection = "(chain A and resid 160 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name CB)"
else:
   selection = "(chain A and resid 160 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name CG)"
else:
   selection = "(chain A and resid 160 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name CD)"
else:
   selection = "(chain A and resid 160 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name OE1)"
else:
   selection = "(chain A and resid 160 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name NE2)"
else:
   selection = "(chain A and resid 160 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name N)"
else:
   selection = "(chain A and resid 164 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name CA)"
else:
   selection = "(chain A and resid 164 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name C)"
else:
   selection = "(chain A and resid 164 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name O)"
else:
   selection = "(chain A and resid 164 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name N)"
else:
   selection = "(chain A and resid 166 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name CA)"
else:
   selection = "(chain A and resid 166 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name C)"
else:
   selection = "(chain A and resid 166 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name O)"
else:
   selection = "(chain A and resid 166 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name CB)"
else:
   selection = "(chain A and resid 166 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name CG)"
else:
   selection = "(chain A and resid 166 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name CD1)"
else:
   selection = "(chain A and resid 166 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name CD2)"
else:
   selection = "(chain A and resid 166 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name N)"
else:
   selection = "(chain A and resid 170 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CA)"
else:
   selection = "(chain A and resid 170 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name C)"
else:
   selection = "(chain A and resid 170 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name O)"
else:
   selection = "(chain A and resid 170 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CB)"
else:
   selection = "(chain A and resid 170 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CG)"
else:
   selection = "(chain A and resid 170 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CD1)"
else:
   selection = "(chain A and resid 170 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CD2)"
else:
   selection = "(chain A and resid 170 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name NE1)"
else:
   selection = "(chain A and resid 170 and name NE1)"
pymol.cmd.select('sele', "element N and name NE1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CE2)"
else:
   selection = "(chain A and resid 170 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CE3)"
else:
   selection = "(chain A and resid 170 and name CE3)"
pymol.cmd.select('sele', "element C and name CE3 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CZ2)"
else:
   selection = "(chain A and resid 170 and name CZ2)"
pymol.cmd.select('sele', "element C and name CZ2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CZ3)"
else:
   selection = "(chain A and resid 170 and name CZ3)"
pymol.cmd.select('sele', "element C and name CZ3 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CH2)"
else:
   selection = "(chain A and resid 170 and name CH2)"
pymol.cmd.select('sele', "element C and name CH2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name N)"
else:
   selection = "(chain A and resid 171 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name CA)"
else:
   selection = "(chain A and resid 171 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name C)"
else:
   selection = "(chain A and resid 171 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name O)"
else:
   selection = "(chain A and resid 171 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name CB)"
else:
   selection = "(chain A and resid 171 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name OG1)"
else:
   selection = "(chain A and resid 171 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name CG2)"
else:
   selection = "(chain A and resid 171 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name N)"
else:
   selection = "(chain A and resid 172 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name CA)"
else:
   selection = "(chain A and resid 172 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name C)"
else:
   selection = "(chain A and resid 172 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name O)"
else:
   selection = "(chain A and resid 172 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name CB)"
else:
   selection = "(chain A and resid 172 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name CG)"
else:
   selection = "(chain A and resid 172 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name CD)"
else:
   selection = "(chain A and resid 172 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name N)"
else:
   selection = "(chain A and resid 177 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name CA)"
else:
   selection = "(chain A and resid 177 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name C)"
else:
   selection = "(chain A and resid 177 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name O)"
else:
   selection = "(chain A and resid 177 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name CB)"
else:
   selection = "(chain A and resid 177 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name CG1)"
else:
   selection = "(chain A and resid 177 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name CG2)"
else:
   selection = "(chain A and resid 177 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name CD1)"
else:
   selection = "(chain A and resid 177 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name N)"
else:
   selection = "(chain A and resid 178 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CA)"
else:
   selection = "(chain A and resid 178 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name C)"
else:
   selection = "(chain A and resid 178 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name O)"
else:
   selection = "(chain A and resid 178 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CB)"
else:
   selection = "(chain A and resid 178 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CG1)"
else:
   selection = "(chain A and resid 178 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CG2)"
else:
   selection = "(chain A and resid 178 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name N)"
else:
   selection = "(chain A and resid 180 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CA)"
else:
   selection = "(chain A and resid 180 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name C)"
else:
   selection = "(chain A and resid 180 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name O)"
else:
   selection = "(chain A and resid 180 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CB)"
else:
   selection = "(chain A and resid 180 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CG)"
else:
   selection = "(chain A and resid 180 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CD1)"
else:
   selection = "(chain A and resid 180 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CD2)"
else:
   selection = "(chain A and resid 180 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CE1)"
else:
   selection = "(chain A and resid 180 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CE2)"
else:
   selection = "(chain A and resid 180 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CZ)"
else:
   selection = "(chain A and resid 180 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name OH)"
else:
   selection = "(chain A and resid 180 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name N)"
else:
   selection = "(chain A and resid 181 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CA)"
else:
   selection = "(chain A and resid 181 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name C)"
else:
   selection = "(chain A and resid 181 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name O)"
else:
   selection = "(chain A and resid 181 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CB)"
else:
   selection = "(chain A and resid 181 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CG)"
else:
   selection = "(chain A and resid 181 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CD)"
else:
   selection = "(chain A and resid 181 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CE)"
else:
   selection = "(chain A and resid 181 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name NZ)"
else:
   selection = "(chain A and resid 181 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name N)"
else:
   selection = "(chain A and resid 182 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name CA)"
else:
   selection = "(chain A and resid 182 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name C)"
else:
   selection = "(chain A and resid 182 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name O)"
else:
   selection = "(chain A and resid 182 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name CB)"
else:
   selection = "(chain A and resid 182 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name CG)"
else:
   selection = "(chain A and resid 182 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name OD1)"
else:
   selection = "(chain A and resid 182 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name OD2)"
else:
   selection = "(chain A and resid 182 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name N)"
else:
   selection = "(chain A and resid 183 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name CA)"
else:
   selection = "(chain A and resid 183 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name C)"
else:
   selection = "(chain A and resid 183 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name O)"
else:
   selection = "(chain A and resid 183 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name CB)"
else:
   selection = "(chain A and resid 183 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name CG)"
else:
   selection = "(chain A and resid 183 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name CD)"
else:
   selection = "(chain A and resid 183 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name OE1)"
else:
   selection = "(chain A and resid 183 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name OE2)"
else:
   selection = "(chain A and resid 183 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name N)"
else:
   selection = "(chain A and resid 187 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name CA)"
else:
   selection = "(chain A and resid 187 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name C)"
else:
   selection = "(chain A and resid 187 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name O)"
else:
   selection = "(chain A and resid 187 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name CB)"
else:
   selection = "(chain A and resid 187 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name CG)"
else:
   selection = "(chain A and resid 187 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name CD)"
else:
   selection = "(chain A and resid 187 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name OE1)"
else:
   selection = "(chain A and resid 187 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 187 and name NE2)"
else:
   selection = "(chain A and resid 187 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188 and name N)"
else:
   selection = "(chain A and resid 188 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188 and name CA)"
else:
   selection = "(chain A and resid 188 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188 and name C)"
else:
   selection = "(chain A and resid 188 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188 and name O)"
else:
   selection = "(chain A and resid 188 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188 and name CB)"
else:
   selection = "(chain A and resid 188 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188 and name CG)"
else:
   selection = "(chain A and resid 188 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188 and name OD1)"
else:
   selection = "(chain A and resid 188 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 188 and name OD2)"
else:
   selection = "(chain A and resid 188 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name N)"
else:
   selection = "(chain A and resid 189 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name CA)"
else:
   selection = "(chain A and resid 189 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name C)"
else:
   selection = "(chain A and resid 189 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name O)"
else:
   selection = "(chain A and resid 189 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name CB)"
else:
   selection = "(chain A and resid 189 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name CG)"
else:
   selection = "(chain A and resid 189 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name CD1)"
else:
   selection = "(chain A and resid 189 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name CD2)"
else:
   selection = "(chain A and resid 189 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name CE1)"
else:
   selection = "(chain A and resid 189 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name CE2)"
else:
   selection = "(chain A and resid 189 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 189 and name CZ)"
else:
   selection = "(chain A and resid 189 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name N)"
else:
   selection = "(chain A and resid 190 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name CA)"
else:
   selection = "(chain A and resid 190 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name C)"
else:
   selection = "(chain A and resid 190 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name O)"
else:
   selection = "(chain A and resid 190 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name CB)"
else:
   selection = "(chain A and resid 190 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name CG)"
else:
   selection = "(chain A and resid 190 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name CD)"
else:
   selection = "(chain A and resid 190 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name N)"
else:
   selection = "(chain A and resid 204 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name CA)"
else:
   selection = "(chain A and resid 204 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name C)"
else:
   selection = "(chain A and resid 204 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name O)"
else:
   selection = "(chain A and resid 204 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name CB)"
else:
   selection = "(chain A and resid 204 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name CG)"
else:
   selection = "(chain A and resid 204 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name CD)"
else:
   selection = "(chain A and resid 204 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name OE1)"
else:
   selection = "(chain A and resid 204 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 204 and name NE2)"
else:
   selection = "(chain A and resid 204 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 205 and name N)"
else:
   selection = "(chain A and resid 205 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 205 and name CA)"
else:
   selection = "(chain A and resid 205 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 205 and name C)"
else:
   selection = "(chain A and resid 205 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 205 and name O)"
else:
   selection = "(chain A and resid 205 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 205 and name CB)"
else:
   selection = "(chain A and resid 205 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 205 and name OG)"
else:
   selection = "(chain A and resid 205 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 207 and name N)"
else:
   selection = "(chain A and resid 207 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 207 and name CA)"
else:
   selection = "(chain A and resid 207 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 207 and name C)"
else:
   selection = "(chain A and resid 207 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 207 and name O)"
else:
   selection = "(chain A and resid 207 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 207 and name CB)"
else:
   selection = "(chain A and resid 207 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 207 and name OG1)"
else:
   selection = "(chain A and resid 207 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 207 and name CG2)"
else:
   selection = "(chain A and resid 207 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name N)"
else:
   selection = "(chain A and resid 209 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name CA)"
else:
   selection = "(chain A and resid 209 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name C)"
else:
   selection = "(chain A and resid 209 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name O)"
else:
   selection = "(chain A and resid 209 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name CB)"
else:
   selection = "(chain A and resid 209 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name CG)"
else:
   selection = "(chain A and resid 209 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name CD)"
else:
   selection = "(chain A and resid 209 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name OE1)"
else:
   selection = "(chain A and resid 209 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name OE2)"
else:
   selection = "(chain A and resid 209 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 210 and name N)"
else:
   selection = "(chain A and resid 210 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 210 and name CA)"
else:
   selection = "(chain A and resid 210 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 210 and name C)"
else:
   selection = "(chain A and resid 210 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 210 and name O)"
else:
   selection = "(chain A and resid 210 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 210 and name CB)"
else:
   selection = "(chain A and resid 210 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 210 and name OG)"
else:
   selection = "(chain A and resid 210 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name N)"
else:
   selection = "(chain A and resid 212 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name CA)"
else:
   selection = "(chain A and resid 212 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name C)"
else:
   selection = "(chain A and resid 212 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name O)"
else:
   selection = "(chain A and resid 212 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name CB)"
else:
   selection = "(chain A and resid 212 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name CG)"
else:
   selection = "(chain A and resid 212 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name OD1)"
else:
   selection = "(chain A and resid 212 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name OD2)"
else:
   selection = "(chain A and resid 212 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name N)"
else:
   selection = "(chain A and resid 214 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name CA)"
else:
   selection = "(chain A and resid 214 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name C)"
else:
   selection = "(chain A and resid 214 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name O)"
else:
   selection = "(chain A and resid 214 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name CB)"
else:
   selection = "(chain A and resid 214 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name CG)"
else:
   selection = "(chain A and resid 214 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name CD1)"
else:
   selection = "(chain A and resid 214 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name CD2)"
else:
   selection = "(chain A and resid 214 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name CE1)"
else:
   selection = "(chain A and resid 214 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name CE2)"
else:
   selection = "(chain A and resid 214 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name CZ)"
else:
   selection = "(chain A and resid 214 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 214 and name OH)"
else:
   selection = "(chain A and resid 214 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 215 and name N)"
else:
   selection = "(chain A and resid 215 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 215 and name CA)"
else:
   selection = "(chain A and resid 215 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 215 and name C)"
else:
   selection = "(chain A and resid 215 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 215 and name O)"
else:
   selection = "(chain A and resid 215 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 215 and name CB)"
else:
   selection = "(chain A and resid 215 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name N)"
else:
   selection = "(chain A and resid 216 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name CA)"
else:
   selection = "(chain A and resid 216 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name C)"
else:
   selection = "(chain A and resid 216 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name O)"
else:
   selection = "(chain A and resid 216 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name CB)"
else:
   selection = "(chain A and resid 216 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name CG)"
else:
   selection = "(chain A and resid 216 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name OD1)"
else:
   selection = "(chain A and resid 216 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name ND2)"
else:
   selection = "(chain A and resid 216 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219 and name N)"
else:
   selection = "(chain A and resid 219 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219 and name CA)"
else:
   selection = "(chain A and resid 219 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219 and name C)"
else:
   selection = "(chain A and resid 219 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219 and name O)"
else:
   selection = "(chain A and resid 219 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219 and name CB)"
else:
   selection = "(chain A and resid 219 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219 and name CG)"
else:
   selection = "(chain A and resid 219 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219 and name CD1)"
else:
   selection = "(chain A and resid 219 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 219 and name CD2)"
else:
   selection = "(chain A and resid 219 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name N)"
else:
   selection = "(chain A and resid 220 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name CA)"
else:
   selection = "(chain A and resid 220 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name C)"
else:
   selection = "(chain A and resid 220 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name O)"
else:
   selection = "(chain A and resid 220 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name CB)"
else:
   selection = "(chain A and resid 220 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name CG)"
else:
   selection = "(chain A and resid 220 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name CD)"
else:
   selection = "(chain A and resid 220 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name CE)"
else:
   selection = "(chain A and resid 220 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 220 and name NZ)"
else:
   selection = "(chain A and resid 220 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name N)"
else:
   selection = "(chain A and resid 221 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name CA)"
else:
   selection = "(chain A and resid 221 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name C)"
else:
   selection = "(chain A and resid 221 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name O)"
else:
   selection = "(chain A and resid 221 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name CB)"
else:
   selection = "(chain A and resid 221 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name CG)"
else:
   selection = "(chain A and resid 221 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name CD1)"
else:
   selection = "(chain A and resid 221 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name CD2)"
else:
   selection = "(chain A and resid 221 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name N)"
else:
   selection = "(chain A and resid 223 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name CA)"
else:
   selection = "(chain A and resid 223 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name C)"
else:
   selection = "(chain A and resid 223 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name O)"
else:
   selection = "(chain A and resid 223 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name CB)"
else:
   selection = "(chain A and resid 223 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name CG)"
else:
   selection = "(chain A and resid 223 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name CD)"
else:
   selection = "(chain A and resid 223 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name NE)"
else:
   selection = "(chain A and resid 223 and name NE)"
pymol.cmd.select('sele', "element N and name NE ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name CZ)"
else:
   selection = "(chain A and resid 223 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name NH1)"
else:
   selection = "(chain A and resid 223 and name NH1)"
pymol.cmd.select('sele', "element N and name NH1 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 223 and name NH2)"
else:
   selection = "(chain A and resid 223 and name NH2)"
pymol.cmd.select('sele', "element N and name NH2 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224 and name N)"
else:
   selection = "(chain A and resid 224 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224 and name CA)"
else:
   selection = "(chain A and resid 224 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224 and name C)"
else:
   selection = "(chain A and resid 224 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224 and name O)"
else:
   selection = "(chain A and resid 224 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224 and name CB)"
else:
   selection = "(chain A and resid 224 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224 and name CG)"
else:
   selection = "(chain A and resid 224 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 224 and name CD)"
else:
   selection = "(chain A and resid 224 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 225 and name N)"
else:
   selection = "(chain A and resid 225 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 225 and name CA)"
else:
   selection = "(chain A and resid 225 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 225 and name C)"
else:
   selection = "(chain A and resid 225 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 225 and name O)"
else:
   selection = "(chain A and resid 225 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 225 and name CB)"
else:
   selection = "(chain A and resid 225 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 225 and name OG)"
else:
   selection = "(chain A and resid 225 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name N)"
else:
   selection = "(chain A and resid 233 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CA)"
else:
   selection = "(chain A and resid 233 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name C)"
else:
   selection = "(chain A and resid 233 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name O)"
else:
   selection = "(chain A and resid 233 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CB)"
else:
   selection = "(chain A and resid 233 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CG)"
else:
   selection = "(chain A and resid 233 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CD1)"
else:
   selection = "(chain A and resid 233 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CD2)"
else:
   selection = "(chain A and resid 233 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CE1)"
else:
   selection = "(chain A and resid 233 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CE2)"
else:
   selection = "(chain A and resid 233 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CZ)"
else:
   selection = "(chain A and resid 233 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name OH)"
else:
   selection = "(chain A and resid 233 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name N)"
else:
   selection = "(chain A and resid 235 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name CA)"
else:
   selection = "(chain A and resid 235 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name C)"
else:
   selection = "(chain A and resid 235 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name O)"
else:
   selection = "(chain A and resid 235 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name CB)"
else:
   selection = "(chain A and resid 235 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name CG)"
else:
   selection = "(chain A and resid 235 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name CD)"
else:
   selection = "(chain A and resid 235 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name OE1)"
else:
   selection = "(chain A and resid 235 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 235 and name NE2)"
else:
   selection = "(chain A and resid 235 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name N)"
else:
   selection = "(chain A and resid 236 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name CA)"
else:
   selection = "(chain A and resid 236 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name C)"
else:
   selection = "(chain A and resid 236 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name O)"
else:
   selection = "(chain A and resid 236 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name CB)"
else:
   selection = "(chain A and resid 236 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name OG1)"
else:
   selection = "(chain A and resid 236 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name CG2)"
else:
   selection = "(chain A and resid 236 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name N)"
else:
   selection = "(chain A and resid 241 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name CA)"
else:
   selection = "(chain A and resid 241 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name C)"
else:
   selection = "(chain A and resid 241 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name O)"
else:
   selection = "(chain A and resid 241 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name CB)"
else:
   selection = "(chain A and resid 241 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name CG)"
else:
   selection = "(chain A and resid 241 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name CD)"
else:
   selection = "(chain A and resid 241 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name CE)"
else:
   selection = "(chain A and resid 241 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 241 and name NZ)"
else:
   selection = "(chain A and resid 241 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name N)"
else:
   selection = "(chain A and resid 242 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CA)"
else:
   selection = "(chain A and resid 242 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name C)"
else:
   selection = "(chain A and resid 242 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name O)"
else:
   selection = "(chain A and resid 242 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CB)"
else:
   selection = "(chain A and resid 242 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CG)"
else:
   selection = "(chain A and resid 242 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CD1)"
else:
   selection = "(chain A and resid 242 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CD2)"
else:
   selection = "(chain A and resid 242 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CE1)"
else:
   selection = "(chain A and resid 242 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CE2)"
else:
   selection = "(chain A and resid 242 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CZ)"
else:
   selection = "(chain A and resid 242 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name OH)"
else:
   selection = "(chain A and resid 242 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name N)"
else:
   selection = "(chain A and resid 248 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name CA)"
else:
   selection = "(chain A and resid 248 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name C)"
else:
   selection = "(chain A and resid 248 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name O)"
else:
   selection = "(chain A and resid 248 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252 and name N)"
else:
   selection = "(chain A and resid 252 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252 and name CA)"
else:
   selection = "(chain A and resid 252 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252 and name C)"
else:
   selection = "(chain A and resid 252 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252 and name O)"
else:
   selection = "(chain A and resid 252 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252 and name CB)"
else:
   selection = "(chain A and resid 252 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252 and name CG)"
else:
   selection = "(chain A and resid 252 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252 and name OD1)"
else:
   selection = "(chain A and resid 252 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 252 and name ND2)"
else:
   selection = "(chain A and resid 252 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name N)"
else:
   selection = "(chain A and resid 268 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name CA)"
else:
   selection = "(chain A and resid 268 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name C)"
else:
   selection = "(chain A and resid 268 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name O)"
else:
   selection = "(chain A and resid 268 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name CB)"
else:
   selection = "(chain A and resid 268 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name N)"
else:
   selection = "(chain A and resid 269 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name CA)"
else:
   selection = "(chain A and resid 269 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name C)"
else:
   selection = "(chain A and resid 269 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name O)"
else:
   selection = "(chain A and resid 269 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name CB)"
else:
   selection = "(chain A and resid 269 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name CG)"
else:
   selection = "(chain A and resid 269 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name SD)"
else:
   selection = "(chain A and resid 269 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name CE)"
else:
   selection = "(chain A and resid 269 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272 and name N)"
else:
   selection = "(chain A and resid 272 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272 and name CA)"
else:
   selection = "(chain A and resid 272 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272 and name C)"
else:
   selection = "(chain A and resid 272 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272 and name O)"
else:
   selection = "(chain A and resid 272 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272 and name CB)"
else:
   selection = "(chain A and resid 272 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name N)"
else:
   selection = "(chain A and resid 273 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name CA)"
else:
   selection = "(chain A and resid 273 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name C)"
else:
   selection = "(chain A and resid 273 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name O)"
else:
   selection = "(chain A and resid 273 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name CB)"
else:
   selection = "(chain A and resid 273 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name CG1)"
else:
   selection = "(chain A and resid 273 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name CG2)"
else:
   selection = "(chain A and resid 273 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 274 and name N)"
else:
   selection = "(chain A and resid 274 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 274 and name CA)"
else:
   selection = "(chain A and resid 274 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 274 and name C)"
else:
   selection = "(chain A and resid 274 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 274 and name O)"
else:
   selection = "(chain A and resid 274 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275 and name N)"
else:
   selection = "(chain A and resid 275 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275 and name CA)"
else:
   selection = "(chain A and resid 275 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275 and name C)"
else:
   selection = "(chain A and resid 275 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275 and name O)"
else:
   selection = "(chain A and resid 275 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275 and name CB)"
else:
   selection = "(chain A and resid 275 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275 and name CG)"
else:
   selection = "(chain A and resid 275 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275 and name OD1)"
else:
   selection = "(chain A and resid 275 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 275 and name ND2)"
else:
   selection = "(chain A and resid 275 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276 and name N)"
else:
   selection = "(chain A and resid 276 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276 and name CA)"
else:
   selection = "(chain A and resid 276 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276 and name C)"
else:
   selection = "(chain A and resid 276 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276 and name O)"
else:
   selection = "(chain A and resid 276 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276 and name CB)"
else:
   selection = "(chain A and resid 276 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276 and name CG1)"
else:
   selection = "(chain A and resid 276 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276 and name CG2)"
else:
   selection = "(chain A and resid 276 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 276 and name CD1)"
else:
   selection = "(chain A and resid 276 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281 and name N)"
else:
   selection = "(chain A and resid 281 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281 and name CA)"
else:
   selection = "(chain A and resid 281 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281 and name C)"
else:
   selection = "(chain A and resid 281 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281 and name O)"
else:
   selection = "(chain A and resid 281 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281 and name CB)"
else:
   selection = "(chain A and resid 281 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281 and name CG)"
else:
   selection = "(chain A and resid 281 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281 and name OD1)"
else:
   selection = "(chain A and resid 281 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 281 and name ND2)"
else:
   selection = "(chain A and resid 281 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name N)"
else:
   selection = "(chain A and resid 290 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name CA)"
else:
   selection = "(chain A and resid 290 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name C)"
else:
   selection = "(chain A and resid 290 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name O)"
else:
   selection = "(chain A and resid 290 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name CB)"
else:
   selection = "(chain A and resid 290 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name CG1)"
else:
   selection = "(chain A and resid 290 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name CG2)"
else:
   selection = "(chain A and resid 290 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name CD1)"
else:
   selection = "(chain A and resid 290 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name N)"
else:
   selection = "(chain A and resid 292 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name CA)"
else:
   selection = "(chain A and resid 292 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name C)"
else:
   selection = "(chain A and resid 292 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name O)"
else:
   selection = "(chain A and resid 292 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name CB)"
else:
   selection = "(chain A and resid 292 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name CG)"
else:
   selection = "(chain A and resid 292 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name CD)"
else:
   selection = "(chain A and resid 292 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name OE1)"
else:
   selection = "(chain A and resid 292 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 292 and name OE2)"
else:
   selection = "(chain A and resid 292 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 293 and name N)"
else:
   selection = "(chain A and resid 293 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 293 and name CA)"
else:
   selection = "(chain A and resid 293 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 293 and name C)"
else:
   selection = "(chain A and resid 293 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 293 and name O)"
else:
   selection = "(chain A and resid 293 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 293 and name CB)"
else:
   selection = "(chain A and resid 293 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294 and name N)"
else:
   selection = "(chain A and resid 294 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294 and name CA)"
else:
   selection = "(chain A and resid 294 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294 and name C)"
else:
   selection = "(chain A and resid 294 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294 and name O)"
else:
   selection = "(chain A and resid 294 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294 and name CB)"
else:
   selection = "(chain A and resid 294 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294 and name CG)"
else:
   selection = "(chain A and resid 294 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 294 and name CD)"
else:
   selection = "(chain A and resid 294 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name N)"
else:
   selection = "(chain A and resid 295 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name CA)"
else:
   selection = "(chain A and resid 295 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name C)"
else:
   selection = "(chain A and resid 295 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name O)"
else:
   selection = "(chain A and resid 295 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name CB)"
else:
   selection = "(chain A and resid 295 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name OG1)"
else:
   selection = "(chain A and resid 295 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name CG2)"
else:
   selection = "(chain A and resid 295 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name N)"
else:
   selection = "(chain A and resid 325 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name CA)"
else:
   selection = "(chain A and resid 325 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name C)"
else:
   selection = "(chain A and resid 325 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name O)"
else:
   selection = "(chain A and resid 325 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name CB)"
else:
   selection = "(chain A and resid 325 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name CG)"
else:
   selection = "(chain A and resid 325 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name OD1)"
else:
   selection = "(chain A and resid 325 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name ND2)"
else:
   selection = "(chain A and resid 325 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name N)"
else:
   selection = "(chain A and resid 18 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name CA)"
else:
   selection = "(chain A and resid 18 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name C)"
else:
   selection = "(chain A and resid 18 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name O)"
else:
   selection = "(chain A and resid 18 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name CB)"
else:
   selection = "(chain A and resid 18 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name OG1)"
else:
   selection = "(chain A and resid 18 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name CG2)"
else:
   selection = "(chain A and resid 18 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name N)"
else:
   selection = "(chain A and resid 20 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name CA)"
else:
   selection = "(chain A and resid 20 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name C)"
else:
   selection = "(chain A and resid 20 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name O)"
else:
   selection = "(chain A and resid 20 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name CB)"
else:
   selection = "(chain A and resid 20 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name CG)"
else:
   selection = "(chain A and resid 20 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name CD)"
else:
   selection = "(chain A and resid 20 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name NE)"
else:
   selection = "(chain A and resid 20 and name NE)"
pymol.cmd.select('sele', "element N and name NE ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name CZ)"
else:
   selection = "(chain A and resid 20 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name NH1)"
else:
   selection = "(chain A and resid 20 and name NH1)"
pymol.cmd.select('sele', "element N and name NH1 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 20 and name NH2)"
else:
   selection = "(chain A and resid 20 and name NH2)"
pymol.cmd.select('sele', "element N and name NH2 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21 and name N)"
else:
   selection = "(chain A and resid 21 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21 and name CA)"
else:
   selection = "(chain A and resid 21 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21 and name C)"
else:
   selection = "(chain A and resid 21 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21 and name O)"
else:
   selection = "(chain A and resid 21 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21 and name CB)"
else:
   selection = "(chain A and resid 21 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21 and name CG1)"
else:
   selection = "(chain A and resid 21 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 21 and name CG2)"
else:
   selection = "(chain A and resid 21 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23 and name N)"
else:
   selection = "(chain A and resid 23 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23 and name CA)"
else:
   selection = "(chain A and resid 23 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23 and name C)"
else:
   selection = "(chain A and resid 23 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23 and name O)"
else:
   selection = "(chain A and resid 23 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23 and name CB)"
else:
   selection = "(chain A and resid 23 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23 and name CG)"
else:
   selection = "(chain A and resid 23 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23 and name CD1)"
else:
   selection = "(chain A and resid 23 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 23 and name CD2)"
else:
   selection = "(chain A and resid 23 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24 and name N)"
else:
   selection = "(chain A and resid 24 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24 and name CA)"
else:
   selection = "(chain A and resid 24 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24 and name C)"
else:
   selection = "(chain A and resid 24 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24 and name O)"
else:
   selection = "(chain A and resid 24 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24 and name CB)"
else:
   selection = "(chain A and resid 24 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24 and name CG1)"
else:
   selection = "(chain A and resid 24 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 24 and name CG2)"
else:
   selection = "(chain A and resid 24 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 29 and name N)"
else:
   selection = "(chain A and resid 29 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 29 and name CA)"
else:
   selection = "(chain A and resid 29 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 29 and name C)"
else:
   selection = "(chain A and resid 29 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 29 and name O)"
else:
   selection = "(chain A and resid 29 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31 and name N)"
else:
   selection = "(chain A and resid 31 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31 and name CA)"
else:
   selection = "(chain A and resid 31 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31 and name C)"
else:
   selection = "(chain A and resid 31 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31 and name O)"
else:
   selection = "(chain A and resid 31 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31 and name CB)"
else:
   selection = "(chain A and resid 31 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31 and name CG1)"
else:
   selection = "(chain A and resid 31 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 31 and name CG2)"
else:
   selection = "(chain A and resid 31 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32 and name N)"
else:
   selection = "(chain A and resid 32 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32 and name CA)"
else:
   selection = "(chain A and resid 32 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32 and name C)"
else:
   selection = "(chain A and resid 32 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32 and name O)"
else:
   selection = "(chain A and resid 32 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32 and name CB)"
else:
   selection = "(chain A and resid 32 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32 and name OG1)"
else:
   selection = "(chain A and resid 32 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 32 and name CG2)"
else:
   selection = "(chain A and resid 32 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name N)"
else:
   selection = "(chain A and resid 33 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CA)"
else:
   selection = "(chain A and resid 33 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name C)"
else:
   selection = "(chain A and resid 33 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name O)"
else:
   selection = "(chain A and resid 33 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CB)"
else:
   selection = "(chain A and resid 33 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CG1)"
else:
   selection = "(chain A and resid 33 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CG2)"
else:
   selection = "(chain A and resid 33 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 33 and name CD1)"
else:
   selection = "(chain A and resid 33 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 37 and name N)"
else:
   selection = "(chain A and resid 37 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 37 and name CA)"
else:
   selection = "(chain A and resid 37 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 37 and name C)"
else:
   selection = "(chain A and resid 37 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 37 and name O)"
else:
   selection = "(chain A and resid 37 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name N)"
else:
   selection = "(chain A and resid 39 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name CA)"
else:
   selection = "(chain A and resid 39 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name C)"
else:
   selection = "(chain A and resid 39 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name O)"
else:
   selection = "(chain A and resid 39 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name CB)"
else:
   selection = "(chain A and resid 39 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name CG)"
else:
   selection = "(chain A and resid 39 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 39 and name CD)"
else:
   selection = "(chain A and resid 39 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name N)"
else:
   selection = "(chain A and resid 44 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CA)"
else:
   selection = "(chain A and resid 44 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name C)"
else:
   selection = "(chain A and resid 44 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name O)"
else:
   selection = "(chain A and resid 44 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CB)"
else:
   selection = "(chain A and resid 44 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CG)"
else:
   selection = "(chain A and resid 44 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CD1)"
else:
   selection = "(chain A and resid 44 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CD2)"
else:
   selection = "(chain A and resid 44 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name NE1)"
else:
   selection = "(chain A and resid 44 and name NE1)"
pymol.cmd.select('sele', "element N and name NE1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CE2)"
else:
   selection = "(chain A and resid 44 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CE3)"
else:
   selection = "(chain A and resid 44 and name CE3)"
pymol.cmd.select('sele', "element C and name CE3 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CZ2)"
else:
   selection = "(chain A and resid 44 and name CZ2)"
pymol.cmd.select('sele', "element C and name CZ2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CZ3)"
else:
   selection = "(chain A and resid 44 and name CZ3)"
pymol.cmd.select('sele', "element C and name CZ3 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 44 and name CH2)"
else:
   selection = "(chain A and resid 44 and name CH2)"
pymol.cmd.select('sele', "element C and name CH2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46 and name N)"
else:
   selection = "(chain A and resid 46 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46 and name CA)"
else:
   selection = "(chain A and resid 46 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46 and name C)"
else:
   selection = "(chain A and resid 46 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46 and name O)"
else:
   selection = "(chain A and resid 46 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46 and name CB)"
else:
   selection = "(chain A and resid 46 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46 and name CG)"
else:
   selection = "(chain A and resid 46 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46 and name OD1)"
else:
   selection = "(chain A and resid 46 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 46 and name OD2)"
else:
   selection = "(chain A and resid 46 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 47 and name N)"
else:
   selection = "(chain A and resid 47 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 47 and name CA)"
else:
   selection = "(chain A and resid 47 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 47 and name C)"
else:
   selection = "(chain A and resid 47 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 47 and name O)"
else:
   selection = "(chain A and resid 47 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 47 and name CB)"
else:
   selection = "(chain A and resid 47 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name N)"
else:
   selection = "(chain A and resid 49 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name CA)"
else:
   selection = "(chain A and resid 49 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name C)"
else:
   selection = "(chain A and resid 49 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name O)"
else:
   selection = "(chain A and resid 49 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name CB)"
else:
   selection = "(chain A and resid 49 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name CG)"
else:
   selection = "(chain A and resid 49 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name CD1)"
else:
   selection = "(chain A and resid 49 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name CD2)"
else:
   selection = "(chain A and resid 49 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name CE1)"
else:
   selection = "(chain A and resid 49 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name CE2)"
else:
   selection = "(chain A and resid 49 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name CZ)"
else:
   selection = "(chain A and resid 49 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 49 and name OH)"
else:
   selection = "(chain A and resid 49 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name N)"
else:
   selection = "(chain A and resid 50 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name CA)"
else:
   selection = "(chain A and resid 50 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name C)"
else:
   selection = "(chain A and resid 50 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name O)"
else:
   selection = "(chain A and resid 50 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name CB)"
else:
   selection = "(chain A and resid 50 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name CG)"
else:
   selection = "(chain A and resid 50 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name CD)"
else:
   selection = "(chain A and resid 50 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name OE1)"
else:
   selection = "(chain A and resid 50 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 50 and name NE2)"
else:
   selection = "(chain A and resid 50 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name N)"
else:
   selection = "(chain A and resid 51 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CA)"
else:
   selection = "(chain A and resid 51 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name C)"
else:
   selection = "(chain A and resid 51 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name O)"
else:
   selection = "(chain A and resid 51 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CB)"
else:
   selection = "(chain A and resid 51 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CG)"
else:
   selection = "(chain A and resid 51 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name CD)"
else:
   selection = "(chain A and resid 51 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name OE1)"
else:
   selection = "(chain A and resid 51 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 51 and name OE2)"
else:
   selection = "(chain A and resid 51 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53 and name N)"
else:
   selection = "(chain A and resid 53 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53 and name CA)"
else:
   selection = "(chain A and resid 53 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53 and name C)"
else:
   selection = "(chain A and resid 53 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53 and name O)"
else:
   selection = "(chain A and resid 53 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53 and name CB)"
else:
   selection = "(chain A and resid 53 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53 and name CG)"
else:
   selection = "(chain A and resid 53 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 53 and name CD)"
else:
   selection = "(chain A and resid 53 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name N)"
else:
   selection = "(chain A and resid 54 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name CA)"
else:
   selection = "(chain A and resid 54 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name C)"
else:
   selection = "(chain A and resid 54 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name O)"
else:
   selection = "(chain A and resid 54 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 54 and name CB)"
else:
   selection = "(chain A and resid 54 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name N)"
else:
   selection = "(chain A and resid 59 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CA)"
else:
   selection = "(chain A and resid 59 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name C)"
else:
   selection = "(chain A and resid 59 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name O)"
else:
   selection = "(chain A and resid 59 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CB)"
else:
   selection = "(chain A and resid 59 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CG)"
else:
   selection = "(chain A and resid 59 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CD1)"
else:
   selection = "(chain A and resid 59 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CD2)"
else:
   selection = "(chain A and resid 59 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CE1)"
else:
   selection = "(chain A and resid 59 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CE2)"
else:
   selection = "(chain A and resid 59 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name CZ)"
else:
   selection = "(chain A and resid 59 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 59 and name OH)"
else:
   selection = "(chain A and resid 59 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name N)"
else:
   selection = "(chain A and resid 62 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name CA)"
else:
   selection = "(chain A and resid 62 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name C)"
else:
   selection = "(chain A and resid 62 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name O)"
else:
   selection = "(chain A and resid 62 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name CB)"
else:
   selection = "(chain A and resid 62 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name CG)"
else:
   selection = "(chain A and resid 62 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name ND1)"
else:
   selection = "(chain A and resid 62 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name CD2)"
else:
   selection = "(chain A and resid 62 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name CE1)"
else:
   selection = "(chain A and resid 62 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name NE2)"
else:
   selection = "(chain A and resid 62 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 63 and name N)"
else:
   selection = "(chain A and resid 63 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 63 and name CA)"
else:
   selection = "(chain A and resid 63 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 63 and name C)"
else:
   selection = "(chain A and resid 63 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 63 and name O)"
else:
   selection = "(chain A and resid 63 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 63 and name CB)"
else:
   selection = "(chain A and resid 63 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name N)"
else:
   selection = "(chain A and resid 64 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name CA)"
else:
   selection = "(chain A and resid 64 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name C)"
else:
   selection = "(chain A and resid 64 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name O)"
else:
   selection = "(chain A and resid 64 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name CB)"
else:
   selection = "(chain A and resid 64 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name CG)"
else:
   selection = "(chain A and resid 64 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name CD)"
else:
   selection = "(chain A and resid 64 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name CE)"
else:
   selection = "(chain A and resid 64 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 64 and name NZ)"
else:
   selection = "(chain A and resid 64 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name N)"
else:
   selection = "(chain A and resid 66 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name CA)"
else:
   selection = "(chain A and resid 66 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name C)"
else:
   selection = "(chain A and resid 66 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name O)"
else:
   selection = "(chain A and resid 66 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name CB)"
else:
   selection = "(chain A and resid 66 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 66 and name OG)"
else:
   selection = "(chain A and resid 66 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68 and name N)"
else:
   selection = "(chain A and resid 68 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68 and name CA)"
else:
   selection = "(chain A and resid 68 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68 and name C)"
else:
   selection = "(chain A and resid 68 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68 and name O)"
else:
   selection = "(chain A and resid 68 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68 and name CB)"
else:
   selection = "(chain A and resid 68 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68 and name OG1)"
else:
   selection = "(chain A and resid 68 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 68 and name CG2)"
else:
   selection = "(chain A and resid 68 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name N)"
else:
   selection = "(chain A and resid 69 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name CA)"
else:
   selection = "(chain A and resid 69 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name C)"
else:
   selection = "(chain A and resid 69 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name O)"
else:
   selection = "(chain A and resid 69 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name CB)"
else:
   selection = "(chain A and resid 69 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name CG)"
else:
   selection = "(chain A and resid 69 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name CD)"
else:
   selection = "(chain A and resid 69 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name CE)"
else:
   selection = "(chain A and resid 69 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 69 and name NZ)"
else:
   selection = "(chain A and resid 69 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name N)"
else:
   selection = "(chain A and resid 71 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name CA)"
else:
   selection = "(chain A and resid 71 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name C)"
else:
   selection = "(chain A and resid 71 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name O)"
else:
   selection = "(chain A and resid 71 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 71 and name CB)"
else:
   selection = "(chain A and resid 71 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name N)"
else:
   selection = "(chain A and resid 81 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CA)"
else:
   selection = "(chain A and resid 81 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name C)"
else:
   selection = "(chain A and resid 81 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name O)"
else:
   selection = "(chain A and resid 81 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CB)"
else:
   selection = "(chain A and resid 81 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name OG1)"
else:
   selection = "(chain A and resid 81 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 81 and name CG2)"
else:
   selection = "(chain A and resid 81 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name N)"
else:
   selection = "(chain A and resid 85 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name CA)"
else:
   selection = "(chain A and resid 85 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name C)"
else:
   selection = "(chain A and resid 85 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name O)"
else:
   selection = "(chain A and resid 85 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name CB)"
else:
   selection = "(chain A and resid 85 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name CG)"
else:
   selection = "(chain A and resid 85 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name CD)"
else:
   selection = "(chain A and resid 85 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name OE1)"
else:
   selection = "(chain A and resid 85 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 85 and name OE2)"
else:
   selection = "(chain A and resid 85 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name N)"
else:
   selection = "(chain A and resid 86 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name CA)"
else:
   selection = "(chain A and resid 86 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name C)"
else:
   selection = "(chain A and resid 86 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name O)"
else:
   selection = "(chain A and resid 86 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name CB)"
else:
   selection = "(chain A and resid 86 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name CG)"
else:
   selection = "(chain A and resid 86 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name ND1)"
else:
   selection = "(chain A and resid 86 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name CD2)"
else:
   selection = "(chain A and resid 86 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name CE1)"
else:
   selection = "(chain A and resid 86 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 86 and name NE2)"
else:
   selection = "(chain A and resid 86 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91 and name N)"
else:
   selection = "(chain A and resid 91 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91 and name CA)"
else:
   selection = "(chain A and resid 91 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91 and name C)"
else:
   selection = "(chain A and resid 91 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91 and name O)"
else:
   selection = "(chain A and resid 91 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91 and name CB)"
else:
   selection = "(chain A and resid 91 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91 and name CG1)"
else:
   selection = "(chain A and resid 91 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 91 and name CG2)"
else:
   selection = "(chain A and resid 91 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 92 and name N)"
else:
   selection = "(chain A and resid 92 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 92 and name CA)"
else:
   selection = "(chain A and resid 92 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 92 and name C)"
else:
   selection = "(chain A and resid 92 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 92 and name O)"
else:
   selection = "(chain A and resid 92 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 92 and name CB)"
else:
   selection = "(chain A and resid 92 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 92 and name SG)"
else:
   selection = "(chain A and resid 92 and name SG)"
pymol.cmd.select('sele', "element S and name SG ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name N)"
else:
   selection = "(chain A and resid 93 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name CA)"
else:
   selection = "(chain A and resid 93 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name C)"
else:
   selection = "(chain A and resid 93 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name O)"
else:
   selection = "(chain A and resid 93 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name CB)"
else:
   selection = "(chain A and resid 93 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name CG)"
else:
   selection = "(chain A and resid 93 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name CD)"
else:
   selection = "(chain A and resid 93 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name CE)"
else:
   selection = "(chain A and resid 93 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 93 and name NZ)"
else:
   selection = "(chain A and resid 93 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95 and name N)"
else:
   selection = "(chain A and resid 95 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95 and name CA)"
else:
   selection = "(chain A and resid 95 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95 and name C)"
else:
   selection = "(chain A and resid 95 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95 and name O)"
else:
   selection = "(chain A and resid 95 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95 and name CB)"
else:
   selection = "(chain A and resid 95 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95 and name CG)"
else:
   selection = "(chain A and resid 95 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95 and name OD1)"
else:
   selection = "(chain A and resid 95 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 95 and name OD2)"
else:
   selection = "(chain A and resid 95 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 97 and name N)"
else:
   selection = "(chain A and resid 97 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 97 and name CA)"
else:
   selection = "(chain A and resid 97 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 97 and name C)"
else:
   selection = "(chain A and resid 97 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 97 and name O)"
else:
   selection = "(chain A and resid 97 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 97 and name CB)"
else:
   selection = "(chain A and resid 97 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 97 and name OG)"
else:
   selection = "(chain A and resid 97 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98 and name N)"
else:
   selection = "(chain A and resid 98 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98 and name CA)"
else:
   selection = "(chain A and resid 98 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98 and name C)"
else:
   selection = "(chain A and resid 98 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98 and name O)"
else:
   selection = "(chain A and resid 98 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98 and name CB)"
else:
   selection = "(chain A and resid 98 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98 and name CG)"
else:
   selection = "(chain A and resid 98 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98 and name OD1)"
else:
   selection = "(chain A and resid 98 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 98 and name OD2)"
else:
   selection = "(chain A and resid 98 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name N)"
else:
   selection = "(chain A and resid 99 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name CA)"
else:
   selection = "(chain A and resid 99 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name C)"
else:
   selection = "(chain A and resid 99 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name O)"
else:
   selection = "(chain A and resid 99 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name CB)"
else:
   selection = "(chain A and resid 99 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name CG)"
else:
   selection = "(chain A and resid 99 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name CD)"
else:
   selection = "(chain A and resid 99 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name NE)"
else:
   selection = "(chain A and resid 99 and name NE)"
pymol.cmd.select('sele', "element N and name NE ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name CZ)"
else:
   selection = "(chain A and resid 99 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name NH1)"
else:
   selection = "(chain A and resid 99 and name NH1)"
pymol.cmd.select('sele', "element N and name NH1 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 99 and name NH2)"
else:
   selection = "(chain A and resid 99 and name NH2)"
pymol.cmd.select('sele', "element N and name NH2 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 102 and name N)"
else:
   selection = "(chain A and resid 102 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 102 and name CA)"
else:
   selection = "(chain A and resid 102 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 102 and name C)"
else:
   selection = "(chain A and resid 102 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 102 and name O)"
else:
   selection = "(chain A and resid 102 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name N)"
else:
   selection = "(chain A and resid 108 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CA)"
else:
   selection = "(chain A and resid 108 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name C)"
else:
   selection = "(chain A and resid 108 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name O)"
else:
   selection = "(chain A and resid 108 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CB)"
else:
   selection = "(chain A and resid 108 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CG)"
else:
   selection = "(chain A and resid 108 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CD1)"
else:
   selection = "(chain A and resid 108 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CD2)"
else:
   selection = "(chain A and resid 108 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CE1)"
else:
   selection = "(chain A and resid 108 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CE2)"
else:
   selection = "(chain A and resid 108 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 108 and name CZ)"
else:
   selection = "(chain A and resid 108 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name N)"
else:
   selection = "(chain A and resid 111 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name CA)"
else:
   selection = "(chain A and resid 111 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name C)"
else:
   selection = "(chain A and resid 111 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 111 and name O)"
else:
   selection = "(chain A and resid 111 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113 and name N)"
else:
   selection = "(chain A and resid 113 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113 and name CA)"
else:
   selection = "(chain A and resid 113 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113 and name C)"
else:
   selection = "(chain A and resid 113 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113 and name O)"
else:
   selection = "(chain A and resid 113 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113 and name CB)"
else:
   selection = "(chain A and resid 113 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113 and name CG1)"
else:
   selection = "(chain A and resid 113 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113 and name CG2)"
else:
   selection = "(chain A and resid 113 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 113 and name CD1)"
else:
   selection = "(chain A and resid 113 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114 and name N)"
else:
   selection = "(chain A and resid 114 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114 and name CA)"
else:
   selection = "(chain A and resid 114 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114 and name C)"
else:
   selection = "(chain A and resid 114 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114 and name O)"
else:
   selection = "(chain A and resid 114 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114 and name CB)"
else:
   selection = "(chain A and resid 114 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114 and name CG1)"
else:
   selection = "(chain A and resid 114 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 114 and name CG2)"
else:
   selection = "(chain A and resid 114 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 115 and name N)"
else:
   selection = "(chain A and resid 115 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 115 and name CA)"
else:
   selection = "(chain A and resid 115 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 115 and name C)"
else:
   selection = "(chain A and resid 115 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 115 and name O)"
else:
   selection = "(chain A and resid 115 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 115 and name CB)"
else:
   selection = "(chain A and resid 115 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name N)"
else:
   selection = "(chain A and resid 118 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CA)"
else:
   selection = "(chain A and resid 118 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name C)"
else:
   selection = "(chain A and resid 118 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name O)"
else:
   selection = "(chain A and resid 118 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CB)"
else:
   selection = "(chain A and resid 118 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CG)"
else:
   selection = "(chain A and resid 118 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CD)"
else:
   selection = "(chain A and resid 118 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name CE)"
else:
   selection = "(chain A and resid 118 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 118 and name NZ)"
else:
   selection = "(chain A and resid 118 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name N)"
else:
   selection = "(chain A and resid 119 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name CA)"
else:
   selection = "(chain A and resid 119 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name C)"
else:
   selection = "(chain A and resid 119 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name O)"
else:
   selection = "(chain A and resid 119 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 119 and name CB)"
else:
   selection = "(chain A and resid 119 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 120 and name N)"
else:
   selection = "(chain A and resid 120 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 120 and name CA)"
else:
   selection = "(chain A and resid 120 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 120 and name C)"
else:
   selection = "(chain A and resid 120 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 120 and name O)"
else:
   selection = "(chain A and resid 120 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 120 and name CB)"
else:
   selection = "(chain A and resid 120 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name N)"
else:
   selection = "(chain A and resid 121 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name CA)"
else:
   selection = "(chain A and resid 121 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name C)"
else:
   selection = "(chain A and resid 121 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name O)"
else:
   selection = "(chain A and resid 121 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name CB)"
else:
   selection = "(chain A and resid 121 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 121 and name SG)"
else:
   selection = "(chain A and resid 121 and name SG)"
pymol.cmd.select('sele', "element S and name SG ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name N)"
else:
   selection = "(chain A and resid 126 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name CA)"
else:
   selection = "(chain A and resid 126 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name C)"
else:
   selection = "(chain A and resid 126 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name O)"
else:
   selection = "(chain A and resid 126 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name CB)"
else:
   selection = "(chain A and resid 126 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name CG)"
else:
   selection = "(chain A and resid 126 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name CD)"
else:
   selection = "(chain A and resid 126 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name CE)"
else:
   selection = "(chain A and resid 126 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name NZ)"
else:
   selection = "(chain A and resid 126 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 127 and name N)"
else:
   selection = "(chain A and resid 127 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 127 and name CA)"
else:
   selection = "(chain A and resid 127 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 127 and name C)"
else:
   selection = "(chain A and resid 127 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 127 and name O)"
else:
   selection = "(chain A and resid 127 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 127 and name CB)"
else:
   selection = "(chain A and resid 127 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129 and name N)"
else:
   selection = "(chain A and resid 129 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129 and name CA)"
else:
   selection = "(chain A and resid 129 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129 and name C)"
else:
   selection = "(chain A and resid 129 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129 and name O)"
else:
   selection = "(chain A and resid 129 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name N)"
else:
   selection = "(chain A and resid 130 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CA)"
else:
   selection = "(chain A and resid 130 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name C)"
else:
   selection = "(chain A and resid 130 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name O)"
else:
   selection = "(chain A and resid 130 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CB)"
else:
   selection = "(chain A and resid 130 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CG)"
else:
   selection = "(chain A and resid 130 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name ND1)"
else:
   selection = "(chain A and resid 130 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CD2)"
else:
   selection = "(chain A and resid 130 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name CE1)"
else:
   selection = "(chain A and resid 130 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 130 and name NE2)"
else:
   selection = "(chain A and resid 130 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name N)"
else:
   selection = "(chain A and resid 134 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name CA)"
else:
   selection = "(chain A and resid 134 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name C)"
else:
   selection = "(chain A and resid 134 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name O)"
else:
   selection = "(chain A and resid 134 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 134 and name CB)"
else:
   selection = "(chain A and resid 134 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name N)"
else:
   selection = "(chain A and resid 137 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CA)"
else:
   selection = "(chain A and resid 137 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name C)"
else:
   selection = "(chain A and resid 137 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name O)"
else:
   selection = "(chain A and resid 137 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CB)"
else:
   selection = "(chain A and resid 137 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CG1)"
else:
   selection = "(chain A and resid 137 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CG2)"
else:
   selection = "(chain A and resid 137 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CD1)"
else:
   selection = "(chain A and resid 137 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name N)"
else:
   selection = "(chain A and resid 139 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name CA)"
else:
   selection = "(chain A and resid 139 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name C)"
else:
   selection = "(chain A and resid 139 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name O)"
else:
   selection = "(chain A and resid 139 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name CB)"
else:
   selection = "(chain A and resid 139 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name CG)"
else:
   selection = "(chain A and resid 139 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name CD1)"
else:
   selection = "(chain A and resid 139 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name CD2)"
else:
   selection = "(chain A and resid 139 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name CE1)"
else:
   selection = "(chain A and resid 139 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name CE2)"
else:
   selection = "(chain A and resid 139 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name CZ)"
else:
   selection = "(chain A and resid 139 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 139 and name OH)"
else:
   selection = "(chain A and resid 139 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140 and name N)"
else:
   selection = "(chain A and resid 140 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140 and name CA)"
else:
   selection = "(chain A and resid 140 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140 and name C)"
else:
   selection = "(chain A and resid 140 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140 and name O)"
else:
   selection = "(chain A and resid 140 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140 and name CB)"
else:
   selection = "(chain A and resid 140 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140 and name OG1)"
else:
   selection = "(chain A and resid 140 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 140 and name CG2)"
else:
   selection = "(chain A and resid 140 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name N)"
else:
   selection = "(chain A and resid 141 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name CA)"
else:
   selection = "(chain A and resid 141 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name C)"
else:
   selection = "(chain A and resid 141 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name O)"
else:
   selection = "(chain A and resid 141 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name CB)"
else:
   selection = "(chain A and resid 141 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name CG1)"
else:
   selection = "(chain A and resid 141 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name CG2)"
else:
   selection = "(chain A and resid 141 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name N)"
else:
   selection = "(chain A and resid 142 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name CA)"
else:
   selection = "(chain A and resid 142 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name C)"
else:
   selection = "(chain A and resid 142 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name O)"
else:
   selection = "(chain A and resid 142 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name CB)"
else:
   selection = "(chain A and resid 142 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name CG)"
else:
   selection = "(chain A and resid 142 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name CD)"
else:
   selection = "(chain A and resid 142 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name CE)"
else:
   selection = "(chain A and resid 142 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name NZ)"
else:
   selection = "(chain A and resid 142 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name N)"
else:
   selection = "(chain A and resid 143 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name CA)"
else:
   selection = "(chain A and resid 143 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name C)"
else:
   selection = "(chain A and resid 143 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name O)"
else:
   selection = "(chain A and resid 143 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name CB)"
else:
   selection = "(chain A and resid 143 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name CG1)"
else:
   selection = "(chain A and resid 143 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name CG2)"
else:
   selection = "(chain A and resid 143 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name N)"
else:
   selection = "(chain A and resid 145 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name CA)"
else:
   selection = "(chain A and resid 145 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name C)"
else:
   selection = "(chain A and resid 145 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name O)"
else:
   selection = "(chain A and resid 145 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name CB)"
else:
   selection = "(chain A and resid 145 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name CG)"
else:
   selection = "(chain A and resid 145 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 145 and name CD)"
else:
   selection = "(chain A and resid 145 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name N)"
else:
   selection = "(chain A and resid 161 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CA)"
else:
   selection = "(chain A and resid 161 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name C)"
else:
   selection = "(chain A and resid 161 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name O)"
else:
   selection = "(chain A and resid 161 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CB)"
else:
   selection = "(chain A and resid 161 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CG)"
else:
   selection = "(chain A and resid 161 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CD)"
else:
   selection = "(chain A and resid 161 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CE)"
else:
   selection = "(chain A and resid 161 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name NZ)"
else:
   selection = "(chain A and resid 161 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name N)"
else:
   selection = "(chain A and resid 163 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CA)"
else:
   selection = "(chain A and resid 163 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name C)"
else:
   selection = "(chain A and resid 163 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name O)"
else:
   selection = "(chain A and resid 163 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CB)"
else:
   selection = "(chain A and resid 163 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name N)"
else:
   selection = "(chain A and resid 164 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name CA)"
else:
   selection = "(chain A and resid 164 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name C)"
else:
   selection = "(chain A and resid 164 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name O)"
else:
   selection = "(chain A and resid 164 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name CB)"
else:
   selection = "(chain A and resid 164 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name OG)"
else:
   selection = "(chain A and resid 164 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name N)"
else:
   selection = "(chain A and resid 166 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name CA)"
else:
   selection = "(chain A and resid 166 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name C)"
else:
   selection = "(chain A and resid 166 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name O)"
else:
   selection = "(chain A and resid 166 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name CB)"
else:
   selection = "(chain A and resid 166 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name OG1)"
else:
   selection = "(chain A and resid 166 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 166 and name CG2)"
else:
   selection = "(chain A and resid 166 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 169 and name N)"
else:
   selection = "(chain A and resid 169 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 169 and name CA)"
else:
   selection = "(chain A and resid 169 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 169 and name C)"
else:
   selection = "(chain A and resid 169 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 169 and name O)"
else:
   selection = "(chain A and resid 169 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 169 and name CB)"
else:
   selection = "(chain A and resid 169 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 169 and name OG)"
else:
   selection = "(chain A and resid 169 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name N)"
else:
   selection = "(chain A and resid 170 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CA)"
else:
   selection = "(chain A and resid 170 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name C)"
else:
   selection = "(chain A and resid 170 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name O)"
else:
   selection = "(chain A and resid 170 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CB)"
else:
   selection = "(chain A and resid 170 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CG)"
else:
   selection = "(chain A and resid 170 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CD)"
else:
   selection = "(chain A and resid 170 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name OE1)"
else:
   selection = "(chain A and resid 170 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name OE2)"
else:
   selection = "(chain A and resid 170 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name N)"
else:
   selection = "(chain A and resid 171 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name CA)"
else:
   selection = "(chain A and resid 171 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name C)"
else:
   selection = "(chain A and resid 171 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name O)"
else:
   selection = "(chain A and resid 171 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name CB)"
else:
   selection = "(chain A and resid 171 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name CG)"
else:
   selection = "(chain A and resid 171 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name CD)"
else:
   selection = "(chain A and resid 171 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name CE)"
else:
   selection = "(chain A and resid 171 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 171 and name NZ)"
else:
   selection = "(chain A and resid 171 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name N)"
else:
   selection = "(chain A and resid 172 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name CA)"
else:
   selection = "(chain A and resid 172 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name C)"
else:
   selection = "(chain A and resid 172 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name O)"
else:
   selection = "(chain A and resid 172 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name CB)"
else:
   selection = "(chain A and resid 172 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name OG1)"
else:
   selection = "(chain A and resid 172 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 172 and name CG2)"
else:
   selection = "(chain A and resid 172 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173 and name N)"
else:
   selection = "(chain A and resid 173 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173 and name CA)"
else:
   selection = "(chain A and resid 173 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173 and name C)"
else:
   selection = "(chain A and resid 173 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173 and name O)"
else:
   selection = "(chain A and resid 173 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173 and name CB)"
else:
   selection = "(chain A and resid 173 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173 and name CG1)"
else:
   selection = "(chain A and resid 173 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173 and name CG2)"
else:
   selection = "(chain A and resid 173 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 173 and name CD1)"
else:
   selection = "(chain A and resid 173 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name N)"
else:
   selection = "(chain A and resid 176 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name CA)"
else:
   selection = "(chain A and resid 176 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name C)"
else:
   selection = "(chain A and resid 176 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name O)"
else:
   selection = "(chain A and resid 176 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name CB)"
else:
   selection = "(chain A and resid 176 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name CG)"
else:
   selection = "(chain A and resid 176 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name SD)"
else:
   selection = "(chain A and resid 176 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name CE)"
else:
   selection = "(chain A and resid 176 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name N)"
else:
   selection = "(chain A and resid 177 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name CA)"
else:
   selection = "(chain A and resid 177 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name C)"
else:
   selection = "(chain A and resid 177 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 177 and name O)"
else:
   selection = "(chain A and resid 177 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name N)"
else:
   selection = "(chain A and resid 180 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name CA)"
else:
   selection = "(chain A and resid 180 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name C)"
else:
   selection = "(chain A and resid 180 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 180 and name O)"
else:
   selection = "(chain A and resid 180 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name N)"
else:
   selection = "(chain A and resid 181 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CA)"
else:
   selection = "(chain A and resid 181 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name C)"
else:
   selection = "(chain A and resid 181 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name O)"
else:
   selection = "(chain A and resid 181 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CB)"
else:
   selection = "(chain A and resid 181 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CG)"
else:
   selection = "(chain A and resid 181 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name OD1)"
else:
   selection = "(chain A and resid 181 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name OD2)"
else:
   selection = "(chain A and resid 181 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185 and name N)"
else:
   selection = "(chain A and resid 185 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185 and name CA)"
else:
   selection = "(chain A and resid 185 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185 and name C)"
else:
   selection = "(chain A and resid 185 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185 and name O)"
else:
   selection = "(chain A and resid 185 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185 and name CB)"
else:
   selection = "(chain A and resid 185 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185 and name CG)"
else:
   selection = "(chain A and resid 185 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185 and name CD1)"
else:
   selection = "(chain A and resid 185 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 185 and name CD2)"
else:
   selection = "(chain A and resid 185 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 186 and name N)"
else:
   selection = "(chain A and resid 186 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 186 and name CA)"
else:
   selection = "(chain A and resid 186 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 186 and name C)"
else:
   selection = "(chain A and resid 186 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 186 and name O)"
else:
   selection = "(chain A and resid 186 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 186 and name CB)"
else:
   selection = "(chain A and resid 186 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 186 and name SG)"
else:
   selection = "(chain A and resid 186 and name SG)"
pymol.cmd.select('sele', "element S and name SG ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name N)"
else:
   selection = "(chain A and resid 190 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name CA)"
else:
   selection = "(chain A and resid 190 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name C)"
else:
   selection = "(chain A and resid 190 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name O)"
else:
   selection = "(chain A and resid 190 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name CB)"
else:
   selection = "(chain A and resid 190 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 190 and name OG)"
else:
   selection = "(chain A and resid 190 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 191 and name N)"
else:
   selection = "(chain A and resid 191 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 191 and name CA)"
else:
   selection = "(chain A and resid 191 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 191 and name C)"
else:
   selection = "(chain A and resid 191 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 191 and name O)"
else:
   selection = "(chain A and resid 191 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name N)"
else:
   selection = "(chain A and resid 192 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name CA)"
else:
   selection = "(chain A and resid 192 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name C)"
else:
   selection = "(chain A and resid 192 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name O)"
else:
   selection = "(chain A and resid 192 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name CB)"
else:
   selection = "(chain A and resid 192 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name CG1)"
else:
   selection = "(chain A and resid 192 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name CG2)"
else:
   selection = "(chain A and resid 192 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name N)"
else:
   selection = "(chain A and resid 198 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name CA)"
else:
   selection = "(chain A and resid 198 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name C)"
else:
   selection = "(chain A and resid 198 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name O)"
else:
   selection = "(chain A and resid 198 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name CB)"
else:
   selection = "(chain A and resid 198 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name CG1)"
else:
   selection = "(chain A and resid 198 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name CG2)"
else:
   selection = "(chain A and resid 198 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199 and name N)"
else:
   selection = "(chain A and resid 199 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199 and name CA)"
else:
   selection = "(chain A and resid 199 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199 and name C)"
else:
   selection = "(chain A and resid 199 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199 and name O)"
else:
   selection = "(chain A and resid 199 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199 and name CB)"
else:
   selection = "(chain A and resid 199 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199 and name CG1)"
else:
   selection = "(chain A and resid 199 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199 and name CG2)"
else:
   selection = "(chain A and resid 199 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 199 and name CD1)"
else:
   selection = "(chain A and resid 199 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name N)"
else:
   selection = "(chain A and resid 201 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name CA)"
else:
   selection = "(chain A and resid 201 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name C)"
else:
   selection = "(chain A and resid 201 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name O)"
else:
   selection = "(chain A and resid 201 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name CB)"
else:
   selection = "(chain A and resid 201 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name CG)"
else:
   selection = "(chain A and resid 201 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name CD)"
else:
   selection = "(chain A and resid 201 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name OE1)"
else:
   selection = "(chain A and resid 201 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name OE2)"
else:
   selection = "(chain A and resid 201 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202 and name N)"
else:
   selection = "(chain A and resid 202 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202 and name CA)"
else:
   selection = "(chain A and resid 202 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202 and name C)"
else:
   selection = "(chain A and resid 202 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202 and name O)"
else:
   selection = "(chain A and resid 202 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202 and name CB)"
else:
   selection = "(chain A and resid 202 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202 and name CG)"
else:
   selection = "(chain A and resid 202 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202 and name CD1)"
else:
   selection = "(chain A and resid 202 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 202 and name CD2)"
else:
   selection = "(chain A and resid 202 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211 and name N)"
else:
   selection = "(chain A and resid 211 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211 and name CA)"
else:
   selection = "(chain A and resid 211 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211 and name C)"
else:
   selection = "(chain A and resid 211 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211 and name O)"
else:
   selection = "(chain A and resid 211 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211 and name CB)"
else:
   selection = "(chain A and resid 211 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211 and name OG1)"
else:
   selection = "(chain A and resid 211 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 211 and name CG2)"
else:
   selection = "(chain A and resid 211 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name N)"
else:
   selection = "(chain A and resid 212 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name CA)"
else:
   selection = "(chain A and resid 212 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name C)"
else:
   selection = "(chain A and resid 212 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name O)"
else:
   selection = "(chain A and resid 212 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 212 and name CB)"
else:
   selection = "(chain A and resid 212 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name N)"
else:
   selection = "(chain A and resid 217 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name CA)"
else:
   selection = "(chain A and resid 217 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name C)"
else:
   selection = "(chain A and resid 217 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name O)"
else:
   selection = "(chain A and resid 217 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name CB)"
else:
   selection = "(chain A and resid 217 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name CG)"
else:
   selection = "(chain A and resid 217 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name CD)"
else:
   selection = "(chain A and resid 217 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name NE)"
else:
   selection = "(chain A and resid 217 and name NE)"
pymol.cmd.select('sele', "element N and name NE ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name CZ)"
else:
   selection = "(chain A and resid 217 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name NH1)"
else:
   selection = "(chain A and resid 217 and name NH1)"
pymol.cmd.select('sele', "element N and name NH1 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 217 and name NH2)"
else:
   selection = "(chain A and resid 217 and name NH2)"
pymol.cmd.select('sele', "element N and name NH2 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218 and name N)"
else:
   selection = "(chain A and resid 218 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218 and name CA)"
else:
   selection = "(chain A and resid 218 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218 and name C)"
else:
   selection = "(chain A and resid 218 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218 and name O)"
else:
   selection = "(chain A and resid 218 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218 and name CB)"
else:
   selection = "(chain A and resid 218 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218 and name CG)"
else:
   selection = "(chain A and resid 218 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218 and name OD1)"
else:
   selection = "(chain A and resid 218 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 218 and name OD2)"
else:
   selection = "(chain A and resid 218 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name N)"
else:
   selection = "(chain A and resid 221 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name CA)"
else:
   selection = "(chain A and resid 221 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name C)"
else:
   selection = "(chain A and resid 221 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name O)"
else:
   selection = "(chain A and resid 221 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name CB)"
else:
   selection = "(chain A and resid 221 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name CG)"
else:
   selection = "(chain A and resid 221 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name OD1)"
else:
   selection = "(chain A and resid 221 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 221 and name ND2)"
else:
   selection = "(chain A and resid 221 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222 and name N)"
else:
   selection = "(chain A and resid 222 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222 and name CA)"
else:
   selection = "(chain A and resid 222 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222 and name C)"
else:
   selection = "(chain A and resid 222 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222 and name O)"
else:
   selection = "(chain A and resid 222 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222 and name CB)"
else:
   selection = "(chain A and resid 222 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222 and name CG)"
else:
   selection = "(chain A and resid 222 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222 and name OD1)"
else:
   selection = "(chain A and resid 222 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 222 and name OD2)"
else:
   selection = "(chain A and resid 222 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name N)"
else:
   selection = "(chain A and resid 227 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CA)"
else:
   selection = "(chain A and resid 227 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name C)"
else:
   selection = "(chain A and resid 227 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name O)"
else:
   selection = "(chain A and resid 227 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CB)"
else:
   selection = "(chain A and resid 227 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CG)"
else:
   selection = "(chain A and resid 227 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CD1)"
else:
   selection = "(chain A and resid 227 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CD2)"
else:
   selection = "(chain A and resid 227 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name NE1)"
else:
   selection = "(chain A and resid 227 and name NE1)"
pymol.cmd.select('sele', "element N and name NE1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CE2)"
else:
   selection = "(chain A and resid 227 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CE3)"
else:
   selection = "(chain A and resid 227 and name CE3)"
pymol.cmd.select('sele', "element C and name CE3 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CZ2)"
else:
   selection = "(chain A and resid 227 and name CZ2)"
pymol.cmd.select('sele', "element C and name CZ2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CZ3)"
else:
   selection = "(chain A and resid 227 and name CZ3)"
pymol.cmd.select('sele', "element C and name CZ3 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 227 and name CH2)"
else:
   selection = "(chain A and resid 227 and name CH2)"
pymol.cmd.select('sele', "element C and name CH2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name N)"
else:
   selection = "(chain A and resid 228 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name CA)"
else:
   selection = "(chain A and resid 228 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name C)"
else:
   selection = "(chain A and resid 228 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name O)"
else:
   selection = "(chain A and resid 228 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name CB)"
else:
   selection = "(chain A and resid 228 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name CG)"
else:
   selection = "(chain A and resid 228 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name CD)"
else:
   selection = "(chain A and resid 228 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name CE)"
else:
   selection = "(chain A and resid 228 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 228 and name NZ)"
else:
   selection = "(chain A and resid 228 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name N)"
else:
   selection = "(chain A and resid 230 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name CA)"
else:
   selection = "(chain A and resid 230 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name C)"
else:
   selection = "(chain A and resid 230 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name O)"
else:
   selection = "(chain A and resid 230 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name CB)"
else:
   selection = "(chain A and resid 230 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name CG)"
else:
   selection = "(chain A and resid 230 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name CD)"
else:
   selection = "(chain A and resid 230 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name OE1)"
else:
   selection = "(chain A and resid 230 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 230 and name OE2)"
else:
   selection = "(chain A and resid 230 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 231 and name N)"
else:
   selection = "(chain A and resid 231 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 231 and name CA)"
else:
   selection = "(chain A and resid 231 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 231 and name C)"
else:
   selection = "(chain A and resid 231 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 231 and name O)"
else:
   selection = "(chain A and resid 231 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 232 and name N)"
else:
   selection = "(chain A and resid 232 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 232 and name CA)"
else:
   selection = "(chain A and resid 232 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 232 and name C)"
else:
   selection = "(chain A and resid 232 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 232 and name O)"
else:
   selection = "(chain A and resid 232 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 232 and name CB)"
else:
   selection = "(chain A and resid 232 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234 and name N)"
else:
   selection = "(chain A and resid 234 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234 and name CA)"
else:
   selection = "(chain A and resid 234 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234 and name C)"
else:
   selection = "(chain A and resid 234 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234 and name O)"
else:
   selection = "(chain A and resid 234 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234 and name CB)"
else:
   selection = "(chain A and resid 234 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234 and name CG)"
else:
   selection = "(chain A and resid 234 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234 and name OD1)"
else:
   selection = "(chain A and resid 234 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 234 and name ND2)"
else:
   selection = "(chain A and resid 234 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name N)"
else:
   selection = "(chain A and resid 236 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name CA)"
else:
   selection = "(chain A and resid 236 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name C)"
else:
   selection = "(chain A and resid 236 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name O)"
else:
   selection = "(chain A and resid 236 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name CB)"
else:
   selection = "(chain A and resid 236 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name CG)"
else:
   selection = "(chain A and resid 236 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name OD1)"
else:
   selection = "(chain A and resid 236 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 236 and name ND2)"
else:
   selection = "(chain A and resid 236 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 238 and name N)"
else:
   selection = "(chain A and resid 238 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 238 and name CA)"
else:
   selection = "(chain A and resid 238 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 238 and name C)"
else:
   selection = "(chain A and resid 238 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 238 and name O)"
else:
   selection = "(chain A and resid 238 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 238 and name CB)"
else:
   selection = "(chain A and resid 238 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name N)"
else:
   selection = "(chain A and resid 239 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name CA)"
else:
   selection = "(chain A and resid 239 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name C)"
else:
   selection = "(chain A and resid 239 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name O)"
else:
   selection = "(chain A and resid 239 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name CB)"
else:
   selection = "(chain A and resid 239 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name CG)"
else:
   selection = "(chain A and resid 239 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name CD)"
else:
   selection = "(chain A and resid 239 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name OE1)"
else:
   selection = "(chain A and resid 239 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name OE2)"
else:
   selection = "(chain A and resid 239 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name N)"
else:
   selection = "(chain A and resid 243 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name CA)"
else:
   selection = "(chain A and resid 243 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name C)"
else:
   selection = "(chain A and resid 243 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name O)"
else:
   selection = "(chain A and resid 243 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name CB)"
else:
   selection = "(chain A and resid 243 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name CG)"
else:
   selection = "(chain A and resid 243 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name CD)"
else:
   selection = "(chain A and resid 243 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name OE1)"
else:
   selection = "(chain A and resid 243 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 243 and name OE2)"
else:
   selection = "(chain A and resid 243 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name N)"
else:
   selection = "(chain A and resid 244 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name CA)"
else:
   selection = "(chain A and resid 244 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name C)"
else:
   selection = "(chain A and resid 244 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name O)"
else:
   selection = "(chain A and resid 244 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name CB)"
else:
   selection = "(chain A and resid 244 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name CG)"
else:
   selection = "(chain A and resid 244 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name CD1)"
else:
   selection = "(chain A and resid 244 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name CD2)"
else:
   selection = "(chain A and resid 244 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name CE1)"
else:
   selection = "(chain A and resid 244 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name CE2)"
else:
   selection = "(chain A and resid 244 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 244 and name CZ)"
else:
   selection = "(chain A and resid 244 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 245 and name N)"
else:
   selection = "(chain A and resid 245 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 245 and name CA)"
else:
   selection = "(chain A and resid 245 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 245 and name C)"
else:
   selection = "(chain A and resid 245 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 245 and name O)"
else:
   selection = "(chain A and resid 245 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247 and name N)"
else:
   selection = "(chain A and resid 247 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247 and name CA)"
else:
   selection = "(chain A and resid 247 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247 and name C)"
else:
   selection = "(chain A and resid 247 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247 and name O)"
else:
   selection = "(chain A and resid 247 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247 and name CB)"
else:
   selection = "(chain A and resid 247 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247 and name CG)"
else:
   selection = "(chain A and resid 247 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 247 and name CD)"
else:
   selection = "(chain A and resid 247 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name N)"
else:
   selection = "(chain A and resid 248 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name CA)"
else:
   selection = "(chain A and resid 248 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name C)"
else:
   selection = "(chain A and resid 248 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name O)"
else:
   selection = "(chain A and resid 248 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name CB)"
else:
   selection = "(chain A and resid 248 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name CG)"
else:
   selection = "(chain A and resid 248 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name ND1)"
else:
   selection = "(chain A and resid 248 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name CD2)"
else:
   selection = "(chain A and resid 248 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name CE1)"
else:
   selection = "(chain A and resid 248 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 248 and name NE2)"
else:
   selection = "(chain A and resid 248 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 249 and name N)"
else:
   selection = "(chain A and resid 249 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 249 and name CA)"
else:
   selection = "(chain A and resid 249 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 249 and name C)"
else:
   selection = "(chain A and resid 249 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 249 and name O)"
else:
   selection = "(chain A and resid 249 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 249 and name CB)"
else:
   selection = "(chain A and resid 249 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254 and name N)"
else:
   selection = "(chain A and resid 254 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254 and name CA)"
else:
   selection = "(chain A and resid 254 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254 and name C)"
else:
   selection = "(chain A and resid 254 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254 and name O)"
else:
   selection = "(chain A and resid 254 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254 and name CB)"
else:
   selection = "(chain A and resid 254 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254 and name CG1)"
else:
   selection = "(chain A and resid 254 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 254 and name CG2)"
else:
   selection = "(chain A and resid 254 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name N)"
else:
   selection = "(chain A and resid 255 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name CA)"
else:
   selection = "(chain A and resid 255 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name C)"
else:
   selection = "(chain A and resid 255 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name O)"
else:
   selection = "(chain A and resid 255 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name CB)"
else:
   selection = "(chain A and resid 255 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name CG)"
else:
   selection = "(chain A and resid 255 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name CD1)"
else:
   selection = "(chain A and resid 255 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name CD2)"
else:
   selection = "(chain A and resid 255 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name CE1)"
else:
   selection = "(chain A and resid 255 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name CE2)"
else:
   selection = "(chain A and resid 255 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name CZ)"
else:
   selection = "(chain A and resid 255 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 255 and name OH)"
else:
   selection = "(chain A and resid 255 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256 and name N)"
else:
   selection = "(chain A and resid 256 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256 and name CA)"
else:
   selection = "(chain A and resid 256 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256 and name C)"
else:
   selection = "(chain A and resid 256 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256 and name O)"
else:
   selection = "(chain A and resid 256 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256 and name CB)"
else:
   selection = "(chain A and resid 256 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256 and name CG)"
else:
   selection = "(chain A and resid 256 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256 and name OD1)"
else:
   selection = "(chain A and resid 256 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 256 and name ND2)"
else:
   selection = "(chain A and resid 256 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name N)"
else:
   selection = "(chain A and resid 260 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name CA)"
else:
   selection = "(chain A and resid 260 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name C)"
else:
   selection = "(chain A and resid 260 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name O)"
else:
   selection = "(chain A and resid 260 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name CB)"
else:
   selection = "(chain A and resid 260 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name CG)"
else:
   selection = "(chain A and resid 260 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name CD)"
else:
   selection = "(chain A and resid 260 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name OE1)"
else:
   selection = "(chain A and resid 260 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name NE2)"
else:
   selection = "(chain A and resid 260 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263 and name N)"
else:
   selection = "(chain A and resid 263 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263 and name CA)"
else:
   selection = "(chain A and resid 263 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263 and name C)"
else:
   selection = "(chain A and resid 263 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263 and name O)"
else:
   selection = "(chain A and resid 263 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263 and name CB)"
else:
   selection = "(chain A and resid 263 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263 and name CG1)"
else:
   selection = "(chain A and resid 263 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 263 and name CG2)"
else:
   selection = "(chain A and resid 263 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name N)"
else:
   selection = "(chain A and resid 268 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name CA)"
else:
   selection = "(chain A and resid 268 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name C)"
else:
   selection = "(chain A and resid 268 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name O)"
else:
   selection = "(chain A and resid 268 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name CB)"
else:
   selection = "(chain A and resid 268 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name CG)"
else:
   selection = "(chain A and resid 268 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name CD1)"
else:
   selection = "(chain A and resid 268 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name CD2)"
else:
   selection = "(chain A and resid 268 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name N)"
else:
   selection = "(chain A and resid 273 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name CA)"
else:
   selection = "(chain A and resid 273 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name C)"
else:
   selection = "(chain A and resid 273 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name O)"
else:
   selection = "(chain A and resid 273 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name CB)"
else:
   selection = "(chain A and resid 273 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name CG1)"
else:
   selection = "(chain A and resid 273 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 273 and name CG2)"
else:
   selection = "(chain A and resid 273 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283 and name N)"
else:
   selection = "(chain A and resid 283 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283 and name CA)"
else:
   selection = "(chain A and resid 283 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283 and name C)"
else:
   selection = "(chain A and resid 283 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283 and name O)"
else:
   selection = "(chain A and resid 283 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283 and name CB)"
else:
   selection = "(chain A and resid 283 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283 and name CG)"
else:
   selection = "(chain A and resid 283 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283 and name CD1)"
else:
   selection = "(chain A and resid 283 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 283 and name CD2)"
else:
   selection = "(chain A and resid 283 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name N)"
else:
   selection = "(chain A and resid 284 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name CA)"
else:
   selection = "(chain A and resid 284 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name C)"
else:
   selection = "(chain A and resid 284 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name O)"
else:
   selection = "(chain A and resid 284 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name CB)"
else:
   selection = "(chain A and resid 284 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name CG)"
else:
   selection = "(chain A and resid 284 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name CD)"
else:
   selection = "(chain A and resid 284 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name CE)"
else:
   selection = "(chain A and resid 284 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 284 and name NZ)"
else:
   selection = "(chain A and resid 284 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 286 and name N)"
else:
   selection = "(chain A and resid 286 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 286 and name CA)"
else:
   selection = "(chain A and resid 286 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 286 and name C)"
else:
   selection = "(chain A and resid 286 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 286 and name O)"
else:
   selection = "(chain A and resid 286 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name N)"
else:
   selection = "(chain A and resid 287 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name CA)"
else:
   selection = "(chain A and resid 287 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name C)"
else:
   selection = "(chain A and resid 287 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name O)"
else:
   selection = "(chain A and resid 287 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name CB)"
else:
   selection = "(chain A and resid 287 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name CG)"
else:
   selection = "(chain A and resid 287 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name ND1)"
else:
   selection = "(chain A and resid 287 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name CD2)"
else:
   selection = "(chain A and resid 287 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name CE1)"
else:
   selection = "(chain A and resid 287 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name NE2)"
else:
   selection = "(chain A and resid 287 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288 and name N)"
else:
   selection = "(chain A and resid 288 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288 and name CA)"
else:
   selection = "(chain A and resid 288 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288 and name C)"
else:
   selection = "(chain A and resid 288 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288 and name O)"
else:
   selection = "(chain A and resid 288 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288 and name CB)"
else:
   selection = "(chain A and resid 288 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288 and name CG1)"
else:
   selection = "(chain A and resid 288 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 288 and name CG2)"
else:
   selection = "(chain A and resid 288 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289 and name N)"
else:
   selection = "(chain A and resid 289 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289 and name CA)"
else:
   selection = "(chain A and resid 289 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289 and name C)"
else:
   selection = "(chain A and resid 289 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289 and name O)"
else:
   selection = "(chain A and resid 289 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289 and name CB)"
else:
   selection = "(chain A and resid 289 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289 and name OG1)"
else:
   selection = "(chain A and resid 289 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 289 and name CG2)"
else:
   selection = "(chain A and resid 289 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name N)"
else:
   selection = "(chain A and resid 290 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name CA)"
else:
   selection = "(chain A and resid 290 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name C)"
else:
   selection = "(chain A and resid 290 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name O)"
else:
   selection = "(chain A and resid 290 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name CB)"
else:
   selection = "(chain A and resid 290 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 290 and name SG)"
else:
   selection = "(chain A and resid 290 and name SG)"
pymol.cmd.select('sele', "element S and name SG ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name N)"
else:
   selection = "(chain A and resid 295 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name CA)"
else:
   selection = "(chain A and resid 295 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name C)"
else:
   selection = "(chain A and resid 295 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name O)"
else:
   selection = "(chain A and resid 295 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name CB)"
else:
   selection = "(chain A and resid 295 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name CG)"
else:
   selection = "(chain A and resid 295 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name CD)"
else:
   selection = "(chain A and resid 295 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name OE1)"
else:
   selection = "(chain A and resid 295 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 295 and name OE2)"
else:
   selection = "(chain A and resid 295 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
cmd.select("sele" , "chain A and SFV-1RER or chain A and TBEV-1URZ")
cmd.remove("!sele")
cmd.remove("not (alt ''+A)")
cmd.alter("all", "alt=''")
cmd.select("alignment_atoms_A", "SFV-1RER///2+4+5+7+8+12+14+15+16+26+28+33+35+36+38+39+40+41+42+48+50+51+52+54+55+56+59+69+71+72+75+76+77+79+81+82+83+101+103+104+105+108+109+110+111+118+119+121+122+126+128+130+131+132+133+134+136+143+145+146+148+149+150+151+152+153+156+157+159+160+164+166+170+171+172+177+178+180+181+182+183+187+188+189+190+204+205+207+209+210+212+214+215+216+219+220+221+223+224+225+233+235+236+241+242+248+252+268+269+272+273+274+275+276+281/CA")
cmd.select("alignment_atoms_B", "TBEV-1URZ///18+20+21+23+24+29+31+32+33+37+39+44+46+47+49+50+51+53+54+59+62+63+64+66+68+69+71+81+85+86+91+92+93+95+97+98+99+111+113+114+115+118+119+120+121+126+127+129+130+134+137+139+140+141+142+143+145+161+163+164+166+169+170+171+172+173+176+177+180+181+185+186+190+191+192+198+199+201+202+211+212+217+218+221+222+227+228+230+231+232+234+236+238+239+243+244+245+247+248+249+254+255+256+260+263+268+273+283+284+286+287+288+289+290+295/CA")
cmd.select("motif_A", "SFV-1RER///2+4+5+7+8+12+14+15+16+26+28+33+35+36+38+39+40+41+42+48+50+51+52+54+55+56+59+69+71+72+75+76+77+79+81+82+83+101+103+104+105+108+109+110+111+118+119+121+122+126+128+130+131+132+133+134+136+143+145+146+148+149+150+151+152+153+156+157+159+160+164+166+170+171+172+177+178+180+181+182+183+187+188+189+190+204+205+207+209+210+212+214+215+216+219+220+221+223+224+225+233+235+236+241+242+248+252+268+269+272+273+274+275+276+281/")
cmd.select("motif_B", "TBEV-1URZ///18+20+21+23+24+29+31+32+33+37+39+44+46+47+49+50+51+53+54+59+62+63+64+66+68+69+71+81+85+86+91+92+93+95+97+98+99+111+113+114+115+118+119+120+121+126+127+129+130+134+137+139+140+141+142+143+145+161+163+164+166+169+170+171+172+173+176+177+180+181+185+186+190+191+192+198+199+201+202+211+212+217+218+221+222+227+228+230+231+232+234+236+238+239+243+244+245+247+248+249+254+255+256+260+263+268+273+283+284+286+287+288+289+290+295/")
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
