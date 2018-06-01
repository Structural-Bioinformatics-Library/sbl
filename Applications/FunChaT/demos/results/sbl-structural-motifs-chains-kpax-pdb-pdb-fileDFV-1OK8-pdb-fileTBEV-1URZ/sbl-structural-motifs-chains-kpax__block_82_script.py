import pymol
from pymol.cgo import *

from pymol.vfont import plain

cgolist = None

cmd.load("/run/netsop/u/home-sam/home/rtetley/projects/proj-soft/sbl/Applications/FunChaT/demos/data/pdb/DFV-1OK8.pdb")
cmd.load("/run/netsop/u/home-sam/home/rtetley/projects/proj-soft/sbl/Applications/FunChaT/demos/data/pdb/TBEV-1URZ.pdb")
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
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name CD)"
else:
   selection = "(chain A and resid 62 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name OE1)"
else:
   selection = "(chain A and resid 62 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 62 and name OE2)"
else:
   selection = "(chain A and resid 62 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 118 and name SD)"
else:
   selection = "(chain A and resid 118 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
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
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name OE1)"
else:
   selection = "(chain A and resid 126 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 126 and name OE2)"
else:
   selection = "(chain A and resid 126 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name N)"
else:
   selection = "(chain A and resid 195 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name CA)"
else:
   selection = "(chain A and resid 195 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name C)"
else:
   selection = "(chain A and resid 195 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name O)"
else:
   selection = "(chain A and resid 195 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name CB)"
else:
   selection = "(chain A and resid 195 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name CG)"
else:
   selection = "(chain A and resid 195 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name CD)"
else:
   selection = "(chain A and resid 195 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name OE1)"
else:
   selection = "(chain A and resid 195 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 195 and name OE2)"
else:
   selection = "(chain A and resid 195 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197 and name N)"
else:
   selection = "(chain A and resid 197 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197 and name CA)"
else:
   selection = "(chain A and resid 197 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197 and name C)"
else:
   selection = "(chain A and resid 197 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197 and name O)"
else:
   selection = "(chain A and resid 197 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197 and name CB)"
else:
   selection = "(chain A and resid 197 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197 and name CG1)"
else:
   selection = "(chain A and resid 197 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 197 and name CG2)"
else:
   selection = "(chain A and resid 197 and name CG2)"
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
   selection = selection + " or (chain A and resid 199 and name CG)"
else:
   selection = "(chain A and resid 199 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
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
   selection = selection + " or (chain A and resid 199 and name CD2)"
else:
   selection = "(chain A and resid 199 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name N)"
else:
   selection = "(chain A and resid 200 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CA)"
else:
   selection = "(chain A and resid 200 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name C)"
else:
   selection = "(chain A and resid 200 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name O)"
else:
   selection = "(chain A and resid 200 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CB)"
else:
   selection = "(chain A and resid 200 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CG)"
else:
   selection = "(chain A and resid 200 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CD)"
else:
   selection = "(chain A and resid 200 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name OE1)"
else:
   selection = "(chain A and resid 200 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name NE2)"
else:
   selection = "(chain A and resid 200 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 201 and name SD)"
else:
   selection = "(chain A and resid 201 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 201 and name CE)"
else:
   selection = "(chain A and resid 201 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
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
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name ND1)"
else:
   selection = "(chain A and resid 209 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name CD2)"
else:
   selection = "(chain A and resid 209 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name CE1)"
else:
   selection = "(chain A and resid 209 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 209 and name NE2)"
else:
   selection = "(chain A and resid 209 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 219 and name CD)"
else:
   selection = "(chain A and resid 219 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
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
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name CD)"
else:
   selection = "(chain A and resid 233 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name OE1)"
else:
   selection = "(chain A and resid 233 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 233 and name NE2)"
else:
   selection = "(chain A and resid 233 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 235 and name OE2)"
else:
   selection = "(chain A and resid 235 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 238 and name CG1)"
else:
   selection = "(chain A and resid 238 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 238 and name CG2)"
else:
   selection = "(chain A and resid 238 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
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
   selection = selection + " or (chain A and resid 239 and name OG1)"
else:
   selection = "(chain A and resid 239 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 239 and name CG2)"
else:
   selection = "(chain A and resid 239 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250 and name N)"
else:
   selection = "(chain A and resid 250 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250 and name CA)"
else:
   selection = "(chain A and resid 250 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250 and name C)"
else:
   selection = "(chain A and resid 250 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250 and name O)"
else:
   selection = "(chain A and resid 250 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250 and name CB)"
else:
   selection = "(chain A and resid 250 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250 and name CG1)"
else:
   selection = "(chain A and resid 250 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 250 and name CG2)"
else:
   selection = "(chain A and resid 250 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253 and name N)"
else:
   selection = "(chain A and resid 253 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253 and name CA)"
else:
   selection = "(chain A and resid 253 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253 and name C)"
else:
   selection = "(chain A and resid 253 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253 and name O)"
else:
   selection = "(chain A and resid 253 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253 and name CB)"
else:
   selection = "(chain A and resid 253 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253 and name CG)"
else:
   selection = "(chain A and resid 253 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253 and name CD1)"
else:
   selection = "(chain A and resid 253 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 253 and name CD2)"
else:
   selection = "(chain A and resid 253 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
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
   selection = selection + " or (chain A and resid 255 and name OG)"
else:
   selection = "(chain A and resid 255 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name N)"
else:
   selection = "(chain A and resid 257 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CA)"
else:
   selection = "(chain A and resid 257 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name C)"
else:
   selection = "(chain A and resid 257 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name O)"
else:
   selection = "(chain A and resid 257 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CB)"
else:
   selection = "(chain A and resid 257 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CG)"
else:
   selection = "(chain A and resid 257 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CD)"
else:
   selection = "(chain A and resid 257 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name OE1)"
else:
   selection = "(chain A and resid 257 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name OE2)"
else:
   selection = "(chain A and resid 257 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 260 and name SD)"
else:
   selection = "(chain A and resid 260 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 260 and name CE)"
else:
   selection = "(chain A and resid 260 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265 and name N)"
else:
   selection = "(chain A and resid 265 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265 and name CA)"
else:
   selection = "(chain A and resid 265 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265 and name C)"
else:
   selection = "(chain A and resid 265 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265 and name O)"
else:
   selection = "(chain A and resid 265 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265 and name CB)"
else:
   selection = "(chain A and resid 265 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265 and name OG1)"
else:
   selection = "(chain A and resid 265 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 265 and name CG2)"
else:
   selection = "(chain A and resid 265 and name CG2)"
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
   selection = selection + " or (chain A and resid 268 and name OG1)"
else:
   selection = "(chain A and resid 268 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 268 and name CG2)"
else:
   selection = "(chain A and resid 268 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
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
   selection = selection + " or (chain A and resid 269 and name CD)"
else:
   selection = "(chain A and resid 269 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name OE1)"
else:
   selection = "(chain A and resid 269 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 269 and name OE2)"
else:
   selection = "(chain A and resid 269 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 272 and name CG)"
else:
   selection = "(chain A and resid 272 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272 and name SD)"
else:
   selection = "(chain A and resid 272 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272 and name CE)"
else:
   selection = "(chain A and resid 272 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name N)"
else:
   selection = "(chain A and resid 299 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name CA)"
else:
   selection = "(chain A and resid 299 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name C)"
else:
   selection = "(chain A and resid 299 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name O)"
else:
   selection = "(chain A and resid 299 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name CB)"
else:
   selection = "(chain A and resid 299 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name CG)"
else:
   selection = "(chain A and resid 299 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name CD1)"
else:
   selection = "(chain A and resid 299 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name CD2)"
else:
   selection = "(chain A and resid 299 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name CE1)"
else:
   selection = "(chain A and resid 299 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name CE2)"
else:
   selection = "(chain A and resid 299 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name CZ)"
else:
   selection = "(chain A and resid 299 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 299 and name OH)"
else:
   selection = "(chain A and resid 299 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303 and name N)"
else:
   selection = "(chain A and resid 303 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303 and name CA)"
else:
   selection = "(chain A and resid 303 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303 and name C)"
else:
   selection = "(chain A and resid 303 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303 and name O)"
else:
   selection = "(chain A and resid 303 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303 and name CB)"
else:
   selection = "(chain A and resid 303 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303 and name OG1)"
else:
   selection = "(chain A and resid 303 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 303 and name CG2)"
else:
   selection = "(chain A and resid 303 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name N)"
else:
   selection = "(chain A and resid 304 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CA)"
else:
   selection = "(chain A and resid 304 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name C)"
else:
   selection = "(chain A and resid 304 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name O)"
else:
   selection = "(chain A and resid 304 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name N)"
else:
   selection = "(chain A and resid 316 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name CA)"
else:
   selection = "(chain A and resid 316 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name C)"
else:
   selection = "(chain A and resid 316 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name O)"
else:
   selection = "(chain A and resid 316 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name CB)"
else:
   selection = "(chain A and resid 316 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name CG)"
else:
   selection = "(chain A and resid 316 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name CD)"
else:
   selection = "(chain A and resid 316 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name OE1)"
else:
   selection = "(chain A and resid 316 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 316 and name NE2)"
else:
   selection = "(chain A and resid 316 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319 and name N)"
else:
   selection = "(chain A and resid 319 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319 and name CA)"
else:
   selection = "(chain A and resid 319 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319 and name C)"
else:
   selection = "(chain A and resid 319 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319 and name O)"
else:
   selection = "(chain A and resid 319 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319 and name CB)"
else:
   selection = "(chain A and resid 319 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319 and name OG1)"
else:
   selection = "(chain A and resid 319 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 319 and name CG2)"
else:
   selection = "(chain A and resid 319 and name CG2)"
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
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name CD)"
else:
   selection = "(chain A and resid 325 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name OE1)"
else:
   selection = "(chain A and resid 325 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name NE2)"
else:
   selection = "(chain A and resid 325 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335 and name N)"
else:
   selection = "(chain A and resid 335 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335 and name CA)"
else:
   selection = "(chain A and resid 335 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335 and name C)"
else:
   selection = "(chain A and resid 335 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335 and name O)"
else:
   selection = "(chain A and resid 335 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335 and name CB)"
else:
   selection = "(chain A and resid 335 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335 and name CG1)"
else:
   selection = "(chain A and resid 335 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335 and name CG2)"
else:
   selection = "(chain A and resid 335 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 335 and name CD1)"
else:
   selection = "(chain A and resid 335 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336 and name N)"
else:
   selection = "(chain A and resid 336 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336 and name CA)"
else:
   selection = "(chain A and resid 336 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336 and name C)"
else:
   selection = "(chain A and resid 336 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336 and name O)"
else:
   selection = "(chain A and resid 336 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336 and name CB)"
else:
   selection = "(chain A and resid 336 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336 and name CG)"
else:
   selection = "(chain A and resid 336 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 336 and name CD)"
else:
   selection = "(chain A and resid 336 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name N)"
else:
   selection = "(chain A and resid 338 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name CA)"
else:
   selection = "(chain A and resid 338 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name C)"
else:
   selection = "(chain A and resid 338 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name O)"
else:
   selection = "(chain A and resid 338 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name CB)"
else:
   selection = "(chain A and resid 338 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name CG)"
else:
   selection = "(chain A and resid 338 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name CD)"
else:
   selection = "(chain A and resid 338 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name OE1)"
else:
   selection = "(chain A and resid 338 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 338 and name OE2)"
else:
   selection = "(chain A and resid 338 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339 and name N)"
else:
   selection = "(chain A and resid 339 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339 and name CA)"
else:
   selection = "(chain A and resid 339 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339 and name C)"
else:
   selection = "(chain A and resid 339 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339 and name O)"
else:
   selection = "(chain A and resid 339 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339 and name CB)"
else:
   selection = "(chain A and resid 339 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339 and name CG1)"
else:
   selection = "(chain A and resid 339 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339 and name CG2)"
else:
   selection = "(chain A and resid 339 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 339 and name CD1)"
else:
   selection = "(chain A and resid 339 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name N)"
else:
   selection = "(chain A and resid 350 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name CA)"
else:
   selection = "(chain A and resid 350 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name C)"
else:
   selection = "(chain A and resid 350 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name O)"
else:
   selection = "(chain A and resid 350 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name CB)"
else:
   selection = "(chain A and resid 350 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name CG)"
else:
   selection = "(chain A and resid 350 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name CD)"
else:
   selection = "(chain A and resid 350 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name NE)"
else:
   selection = "(chain A and resid 350 and name NE)"
pymol.cmd.select('sele', "element N and name NE ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name CZ)"
else:
   selection = "(chain A and resid 350 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name NH1)"
else:
   selection = "(chain A and resid 350 and name NH1)"
pymol.cmd.select('sele', "element N and name NH1 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 350 and name NH2)"
else:
   selection = "(chain A and resid 350 and name NH2)"
pymol.cmd.select('sele', "element N and name NH2 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352 and name N)"
else:
   selection = "(chain A and resid 352 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352 and name CA)"
else:
   selection = "(chain A and resid 352 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352 and name C)"
else:
   selection = "(chain A and resid 352 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352 and name O)"
else:
   selection = "(chain A and resid 352 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352 and name CB)"
else:
   selection = "(chain A and resid 352 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352 and name CG1)"
else:
   selection = "(chain A and resid 352 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352 and name CG2)"
else:
   selection = "(chain A and resid 352 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 352 and name CD1)"
else:
   selection = "(chain A and resid 352 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353 and name N)"
else:
   selection = "(chain A and resid 353 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353 and name CA)"
else:
   selection = "(chain A and resid 353 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353 and name C)"
else:
   selection = "(chain A and resid 353 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353 and name O)"
else:
   selection = "(chain A and resid 353 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353 and name CB)"
else:
   selection = "(chain A and resid 353 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353 and name OG1)"
else:
   selection = "(chain A and resid 353 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 353 and name CG2)"
else:
   selection = "(chain A and resid 353 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name N)"
else:
   selection = "(chain A and resid 356 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name CA)"
else:
   selection = "(chain A and resid 356 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name C)"
else:
   selection = "(chain A and resid 356 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name O)"
else:
   selection = "(chain A and resid 356 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name CB)"
else:
   selection = "(chain A and resid 356 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name CG)"
else:
   selection = "(chain A and resid 356 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name CD)"
else:
   selection = "(chain A and resid 356 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name N)"
else:
   selection = "(chain A and resid 358 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CA)"
else:
   selection = "(chain A and resid 358 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name C)"
else:
   selection = "(chain A and resid 358 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name O)"
else:
   selection = "(chain A and resid 358 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CB)"
else:
   selection = "(chain A and resid 358 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CG1)"
else:
   selection = "(chain A and resid 358 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CG2)"
else:
   selection = "(chain A and resid 358 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name N)"
else:
   selection = "(chain A and resid 359 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name CA)"
else:
   selection = "(chain A and resid 359 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name C)"
else:
   selection = "(chain A and resid 359 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name O)"
else:
   selection = "(chain A and resid 359 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name CB)"
else:
   selection = "(chain A and resid 359 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name OG1)"
else:
   selection = "(chain A and resid 359 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name CG2)"
else:
   selection = "(chain A and resid 359 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name N)"
else:
   selection = "(chain A and resid 368 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name CA)"
else:
   selection = "(chain A and resid 368 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name C)"
else:
   selection = "(chain A and resid 368 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name O)"
else:
   selection = "(chain A and resid 368 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name CB)"
else:
   selection = "(chain A and resid 368 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name CG)"
else:
   selection = "(chain A and resid 368 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name CD)"
else:
   selection = "(chain A and resid 368 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name OE1)"
else:
   selection = "(chain A and resid 368 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 368 and name OE2)"
else:
   selection = "(chain A and resid 368 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371 and name N)"
else:
   selection = "(chain A and resid 371 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371 and name CA)"
else:
   selection = "(chain A and resid 371 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371 and name C)"
else:
   selection = "(chain A and resid 371 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371 and name O)"
else:
   selection = "(chain A and resid 371 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371 and name CB)"
else:
   selection = "(chain A and resid 371 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371 and name CG)"
else:
   selection = "(chain A and resid 371 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 371 and name CD)"
else:
   selection = "(chain A and resid 371 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name N)"
else:
   selection = "(chain A and resid 376 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name CA)"
else:
   selection = "(chain A and resid 376 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name C)"
else:
   selection = "(chain A and resid 376 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name O)"
else:
   selection = "(chain A and resid 376 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name CB)"
else:
   selection = "(chain A and resid 376 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name OG)"
else:
   selection = "(chain A and resid 376 and name OG)"
pymol.cmd.select('sele', "element O and name OG ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379 and name N)"
else:
   selection = "(chain A and resid 379 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379 and name CA)"
else:
   selection = "(chain A and resid 379 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379 and name C)"
else:
   selection = "(chain A and resid 379 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379 and name O)"
else:
   selection = "(chain A and resid 379 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379 and name CB)"
else:
   selection = "(chain A and resid 379 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379 and name CG1)"
else:
   selection = "(chain A and resid 379 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379 and name CG2)"
else:
   selection = "(chain A and resid 379 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 379 and name CD1)"
else:
   selection = "(chain A and resid 379 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 128 and name OG1)"
else:
   selection = "(chain A and resid 128 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name CG2)"
else:
   selection = "(chain A and resid 128 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name N)"
else:
   selection = "(chain A and resid 196 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name CA)"
else:
   selection = "(chain A and resid 196 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name C)"
else:
   selection = "(chain A and resid 196 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name O)"
else:
   selection = "(chain A and resid 196 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name CB)"
else:
   selection = "(chain A and resid 196 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name CG)"
else:
   selection = "(chain A and resid 196 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name CD)"
else:
   selection = "(chain A and resid 196 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name OE1)"
else:
   selection = "(chain A and resid 196 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 196 and name NE2)"
else:
   selection = "(chain A and resid 196 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 200 and name N)"
else:
   selection = "(chain A and resid 200 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CA)"
else:
   selection = "(chain A and resid 200 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name C)"
else:
   selection = "(chain A and resid 200 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name O)"
else:
   selection = "(chain A and resid 200 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CB)"
else:
   selection = "(chain A and resid 200 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CG)"
else:
   selection = "(chain A and resid 200 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CD1)"
else:
   selection = "(chain A and resid 200 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 200 and name CD2)"
else:
   selection = "(chain A and resid 200 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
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
   selection = selection + " or (chain A and resid 216 and name ND1)"
else:
   selection = "(chain A and resid 216 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name CD2)"
else:
   selection = "(chain A and resid 216 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name CE1)"
else:
   selection = "(chain A and resid 216 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 216 and name NE2)"
else:
   selection = "(chain A and resid 216 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 226 and name N)"
else:
   selection = "(chain A and resid 226 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 226 and name CA)"
else:
   selection = "(chain A and resid 226 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 226 and name C)"
else:
   selection = "(chain A and resid 226 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 226 and name O)"
else:
   selection = "(chain A and resid 226 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 226 and name CB)"
else:
   selection = "(chain A and resid 226 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 226 and name CG)"
else:
   selection = "(chain A and resid 226 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 226 and name CD)"
else:
   selection = "(chain A and resid 226 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237 and name N)"
else:
   selection = "(chain A and resid 237 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237 and name CA)"
else:
   selection = "(chain A and resid 237 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237 and name C)"
else:
   selection = "(chain A and resid 237 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237 and name O)"
else:
   selection = "(chain A and resid 237 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237 and name CB)"
else:
   selection = "(chain A and resid 237 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237 and name CG)"
else:
   selection = "(chain A and resid 237 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237 and name OD1)"
else:
   selection = "(chain A and resid 237 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 237 and name ND2)"
else:
   selection = "(chain A and resid 237 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 242 and name CG1)"
else:
   selection = "(chain A and resid 242 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 242 and name CG2)"
else:
   selection = "(chain A and resid 242 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 257 and name N)"
else:
   selection = "(chain A and resid 257 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CA)"
else:
   selection = "(chain A and resid 257 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name C)"
else:
   selection = "(chain A and resid 257 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name O)"
else:
   selection = "(chain A and resid 257 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CB)"
else:
   selection = "(chain A and resid 257 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CG)"
else:
   selection = "(chain A and resid 257 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CD1)"
else:
   selection = "(chain A and resid 257 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 257 and name CD2)"
else:
   selection = "(chain A and resid 257 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259 and name N)"
else:
   selection = "(chain A and resid 259 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259 and name CA)"
else:
   selection = "(chain A and resid 259 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259 and name C)"
else:
   selection = "(chain A and resid 259 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259 and name O)"
else:
   selection = "(chain A and resid 259 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259 and name CB)"
else:
   selection = "(chain A and resid 259 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259 and name CG)"
else:
   selection = "(chain A and resid 259 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259 and name OD1)"
else:
   selection = "(chain A and resid 259 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 259 and name OD2)"
else:
   selection = "(chain A and resid 259 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261 and name N)"
else:
   selection = "(chain A and resid 261 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261 and name CA)"
else:
   selection = "(chain A and resid 261 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261 and name C)"
else:
   selection = "(chain A and resid 261 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261 and name O)"
else:
   selection = "(chain A and resid 261 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261 and name CB)"
else:
   selection = "(chain A and resid 261 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261 and name OG1)"
else:
   selection = "(chain A and resid 261 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 261 and name CG2)"
else:
   selection = "(chain A and resid 261 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264 and name N)"
else:
   selection = "(chain A and resid 264 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264 and name CA)"
else:
   selection = "(chain A and resid 264 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264 and name C)"
else:
   selection = "(chain A and resid 264 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264 and name O)"
else:
   selection = "(chain A and resid 264 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264 and name CB)"
else:
   selection = "(chain A and resid 264 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264 and name CG)"
else:
   selection = "(chain A and resid 264 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264 and name CD1)"
else:
   selection = "(chain A and resid 264 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 264 and name CD2)"
else:
   selection = "(chain A and resid 264 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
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
   selection = selection + " or (chain A and resid 272 and name CG)"
else:
   selection = "(chain A and resid 272 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 272 and name CD)"
else:
   selection = "(chain A and resid 272 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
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
   selection = selection + " or (chain A and resid 304 and name N)"
else:
   selection = "(chain A and resid 304 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CA)"
else:
   selection = "(chain A and resid 304 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name C)"
else:
   selection = "(chain A and resid 304 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name O)"
else:
   selection = "(chain A and resid 304 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CB)"
else:
   selection = "(chain A and resid 304 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CG)"
else:
   selection = "(chain A and resid 304 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CD1)"
else:
   selection = "(chain A and resid 304 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CD2)"
else:
   selection = "(chain A and resid 304 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CE1)"
else:
   selection = "(chain A and resid 304 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CE2)"
else:
   selection = "(chain A and resid 304 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name CZ)"
else:
   selection = "(chain A and resid 304 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 304 and name OH)"
else:
   selection = "(chain A and resid 304 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308 and name N)"
else:
   selection = "(chain A and resid 308 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308 and name CA)"
else:
   selection = "(chain A and resid 308 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308 and name C)"
else:
   selection = "(chain A and resid 308 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308 and name O)"
else:
   selection = "(chain A and resid 308 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308 and name CB)"
else:
   selection = "(chain A and resid 308 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308 and name CG)"
else:
   selection = "(chain A and resid 308 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308 and name OD1)"
else:
   selection = "(chain A and resid 308 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 308 and name OD2)"
else:
   selection = "(chain A and resid 308 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name N)"
else:
   selection = "(chain A and resid 311 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name CA)"
else:
   selection = "(chain A and resid 311 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name C)"
else:
   selection = "(chain A and resid 311 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name O)"
else:
   selection = "(chain A and resid 311 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name CB)"
else:
   selection = "(chain A and resid 311 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name CG)"
else:
   selection = "(chain A and resid 311 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name CD)"
else:
   selection = "(chain A and resid 311 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name CE)"
else:
   selection = "(chain A and resid 311 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 311 and name NZ)"
else:
   selection = "(chain A and resid 311 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name N)"
else:
   selection = "(chain A and resid 323 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name CA)"
else:
   selection = "(chain A and resid 323 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name C)"
else:
   selection = "(chain A and resid 323 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name O)"
else:
   selection = "(chain A and resid 323 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name CB)"
else:
   selection = "(chain A and resid 323 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name CG)"
else:
   selection = "(chain A and resid 323 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name ND1)"
else:
   selection = "(chain A and resid 323 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name CD2)"
else:
   selection = "(chain A and resid 323 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name CE1)"
else:
   selection = "(chain A and resid 323 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 323 and name NE2)"
else:
   selection = "(chain A and resid 323 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 325 and name OG1)"
else:
   selection = "(chain A and resid 325 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 325 and name CG2)"
else:
   selection = "(chain A and resid 325 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330 and name N)"
else:
   selection = "(chain A and resid 330 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330 and name CA)"
else:
   selection = "(chain A and resid 330 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330 and name C)"
else:
   selection = "(chain A and resid 330 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330 and name O)"
else:
   selection = "(chain A and resid 330 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330 and name CB)"
else:
   selection = "(chain A and resid 330 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330 and name CG1)"
else:
   selection = "(chain A and resid 330 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 330 and name CG2)"
else:
   selection = "(chain A and resid 330 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340 and name N)"
else:
   selection = "(chain A and resid 340 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340 and name CA)"
else:
   selection = "(chain A and resid 340 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340 and name C)"
else:
   selection = "(chain A and resid 340 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340 and name O)"
else:
   selection = "(chain A and resid 340 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340 and name CB)"
else:
   selection = "(chain A and resid 340 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340 and name CG1)"
else:
   selection = "(chain A and resid 340 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340 and name CG2)"
else:
   selection = "(chain A and resid 340 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 340 and name CD1)"
else:
   selection = "(chain A and resid 340 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341 and name N)"
else:
   selection = "(chain A and resid 341 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341 and name CA)"
else:
   selection = "(chain A and resid 341 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341 and name C)"
else:
   selection = "(chain A and resid 341 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341 and name O)"
else:
   selection = "(chain A and resid 341 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341 and name CB)"
else:
   selection = "(chain A and resid 341 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341 and name CG)"
else:
   selection = "(chain A and resid 341 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 341 and name CD)"
else:
   selection = "(chain A and resid 341 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name N)"
else:
   selection = "(chain A and resid 343 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name CA)"
else:
   selection = "(chain A and resid 343 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name C)"
else:
   selection = "(chain A and resid 343 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name O)"
else:
   selection = "(chain A and resid 343 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name CB)"
else:
   selection = "(chain A and resid 343 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name CG)"
else:
   selection = "(chain A and resid 343 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name CD)"
else:
   selection = "(chain A and resid 343 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name NE)"
else:
   selection = "(chain A and resid 343 and name NE)"
pymol.cmd.select('sele', "element N and name NE ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name CZ)"
else:
   selection = "(chain A and resid 343 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name NH1)"
else:
   selection = "(chain A and resid 343 and name NH1)"
pymol.cmd.select('sele', "element N and name NH1 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 343 and name NH2)"
else:
   selection = "(chain A and resid 343 and name NH2)"
pymol.cmd.select('sele', "element N and name NH2 ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 344 and name N)"
else:
   selection = "(chain A and resid 344 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 344 and name CA)"
else:
   selection = "(chain A and resid 344 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 344 and name C)"
else:
   selection = "(chain A and resid 344 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 344 and name O)"
else:
   selection = "(chain A and resid 344 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 344 and name CB)"
else:
   selection = "(chain A and resid 344 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name N)"
else:
   selection = "(chain A and resid 356 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name CA)"
else:
   selection = "(chain A and resid 356 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name C)"
else:
   selection = "(chain A and resid 356 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name O)"
else:
   selection = "(chain A and resid 356 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name CB)"
else:
   selection = "(chain A and resid 356 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name CG)"
else:
   selection = "(chain A and resid 356 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name SD)"
else:
   selection = "(chain A and resid 356 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 356 and name CE)"
else:
   selection = "(chain A and resid 356 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name N)"
else:
   selection = "(chain A and resid 358 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CA)"
else:
   selection = "(chain A and resid 358 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name C)"
else:
   selection = "(chain A and resid 358 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name O)"
else:
   selection = "(chain A and resid 358 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CB)"
else:
   selection = "(chain A and resid 358 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CG1)"
else:
   selection = "(chain A and resid 358 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CG2)"
else:
   selection = "(chain A and resid 358 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 358 and name CD1)"
else:
   selection = "(chain A and resid 358 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name N)"
else:
   selection = "(chain A and resid 359 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name CA)"
else:
   selection = "(chain A and resid 359 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name C)"
else:
   selection = "(chain A and resid 359 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name O)"
else:
   selection = "(chain A and resid 359 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name CB)"
else:
   selection = "(chain A and resid 359 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name OG1)"
else:
   selection = "(chain A and resid 359 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 359 and name CG2)"
else:
   selection = "(chain A and resid 359 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362 and name N)"
else:
   selection = "(chain A and resid 362 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362 and name CA)"
else:
   selection = "(chain A and resid 362 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362 and name C)"
else:
   selection = "(chain A and resid 362 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362 and name O)"
else:
   selection = "(chain A and resid 362 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362 and name CB)"
else:
   selection = "(chain A and resid 362 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362 and name CG)"
else:
   selection = "(chain A and resid 362 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 362 and name CD)"
else:
   selection = "(chain A and resid 362 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364 and name N)"
else:
   selection = "(chain A and resid 364 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364 and name CA)"
else:
   selection = "(chain A and resid 364 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364 and name C)"
else:
   selection = "(chain A and resid 364 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364 and name O)"
else:
   selection = "(chain A and resid 364 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364 and name CB)"
else:
   selection = "(chain A and resid 364 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364 and name CG1)"
else:
   selection = "(chain A and resid 364 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364 and name CG2)"
else:
   selection = "(chain A and resid 364 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 364 and name CD1)"
else:
   selection = "(chain A and resid 364 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name N)"
else:
   selection = "(chain A and resid 365 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name CA)"
else:
   selection = "(chain A and resid 365 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name C)"
else:
   selection = "(chain A and resid 365 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name O)"
else:
   selection = "(chain A and resid 365 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name CB)"
else:
   selection = "(chain A and resid 365 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name CG)"
else:
   selection = "(chain A and resid 365 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name CD)"
else:
   selection = "(chain A and resid 365 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name OE1)"
else:
   selection = "(chain A and resid 365 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 365 and name OE2)"
else:
   selection = "(chain A and resid 365 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name N)"
else:
   selection = "(chain A and resid 373 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name CA)"
else:
   selection = "(chain A and resid 373 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name C)"
else:
   selection = "(chain A and resid 373 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name O)"
else:
   selection = "(chain A and resid 373 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name CB)"
else:
   selection = "(chain A and resid 373 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name CG)"
else:
   selection = "(chain A and resid 373 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name CD)"
else:
   selection = "(chain A and resid 373 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name OE1)"
else:
   selection = "(chain A and resid 373 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 373 and name OE2)"
else:
   selection = "(chain A and resid 373 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name N)"
else:
   selection = "(chain A and resid 376 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name CA)"
else:
   selection = "(chain A and resid 376 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name C)"
else:
   selection = "(chain A and resid 376 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name O)"
else:
   selection = "(chain A and resid 376 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name CB)"
else:
   selection = "(chain A and resid 376 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name CG)"
else:
   selection = "(chain A and resid 376 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name CD1)"
else:
   selection = "(chain A and resid 376 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 376 and name CD2)"
else:
   selection = "(chain A and resid 376 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381 and name N)"
else:
   selection = "(chain A and resid 381 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381 and name CA)"
else:
   selection = "(chain A and resid 381 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381 and name C)"
else:
   selection = "(chain A and resid 381 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381 and name O)"
else:
   selection = "(chain A and resid 381 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381 and name CB)"
else:
   selection = "(chain A and resid 381 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381 and name CG)"
else:
   selection = "(chain A and resid 381 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381 and name OD1)"
else:
   selection = "(chain A and resid 381 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 381 and name ND2)"
else:
   selection = "(chain A and resid 381 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name N)"
else:
   selection = "(chain A and resid 384 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name CA)"
else:
   selection = "(chain A and resid 384 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name C)"
else:
   selection = "(chain A and resid 384 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name O)"
else:
   selection = "(chain A and resid 384 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name CB)"
else:
   selection = "(chain A and resid 384 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name CG)"
else:
   selection = "(chain A and resid 384 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name CD1)"
else:
   selection = "(chain A and resid 384 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name CD2)"
else:
   selection = "(chain A and resid 384 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name CE1)"
else:
   selection = "(chain A and resid 384 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name CE2)"
else:
   selection = "(chain A and resid 384 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name CZ)"
else:
   selection = "(chain A and resid 384 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 384 and name OH)"
else:
   selection = "(chain A and resid 384 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
cmd.select("sele" , "chain A and DFV-1OK8 or chain A and TBEV-1URZ")
cmd.remove("!sele")
cmd.remove("not (alt ''+A)")
cmd.alter("all", "alt=''")
cmd.select("alignment_atoms_A", "DFV-1OK8///62+91+118+126+195+197+199+200+201+205+209+217+219+233+235+238+239+250+253+255+257+260+265+268+269+272+299+303+304+316+319+325+335+336+338+339+350+352+353+356+358+359+368+371+376/CA")
cmd.select("alignment_atoms_B", "TBEV-1URZ///62+91+118+128+196+198+200+201+202+212+216+224+226+237+239+242+243+254+257+259+261+264+269+272+273+276+304+308+311+323+325+330+340+341+343+344+356+358+359+362+364+365+373+376+381/CA")
cmd.select("motif_A", "DFV-1OK8///62+91+118+126+195+197+199+200+201+205+209+217+219+233+235+238+239+250+253+255+257+260+265+268+269+272+299+303+304+316+319+325+335+336+338+339+350+352+353+356+358+359+368+371+376/")
cmd.select("motif_B", "TBEV-1URZ///62+91+118+128+196+198+200+201+202+212+216+224+226+237+239+242+243+254+257+259+261+264+269+272+273+276+304+308+311+323+325+330+340+341+343+344+356+358+359+362+364+365+373+376+381/")
cmd.pair_fit("alignment_atoms_A", "alignment_atoms_B")
cmd.hide("lines", "all")
cmd.show("cartoon", "all")
cmd.color("wheat","DFV-1OK8")
cmd.color("grey","TBEV-1URZ")
cmd.color("ruby","alignment_atoms_A")
cmd.color("skyblue","alignment_atoms_B")
cmd.show("spheres","alignment_atoms_A")
cmd.show("spheres","alignment_atoms_B")
cmd.set("seq_view", "on")
