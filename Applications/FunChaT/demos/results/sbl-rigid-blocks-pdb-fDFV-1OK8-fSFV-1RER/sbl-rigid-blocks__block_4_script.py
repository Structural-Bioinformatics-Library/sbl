import pymol
from pymol.cgo import *

from pymol.vfont import plain

cgolist = None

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
   selection = selection + " or (chain A and resid 25 and name N)"
else:
   selection = "(chain A and resid 25 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25 and name CA)"
else:
   selection = "(chain A and resid 25 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25 and name C)"
else:
   selection = "(chain A and resid 25 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25 and name O)"
else:
   selection = "(chain A and resid 25 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25 and name CB)"
else:
   selection = "(chain A and resid 25 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25 and name CG)"
else:
   selection = "(chain A and resid 25 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25 and name CD1)"
else:
   selection = "(chain A and resid 25 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 25 and name CD2)"
else:
   selection = "(chain A and resid 25 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name OE1)"
else:
   selection = "(chain A and resid 26 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 26 and name OE2)"
else:
   selection = "(chain A and resid 26 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 33 and name OG1)"
else:
   selection = "(chain A and resid 33 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 34 and name N)"
else:
   selection = "(chain A and resid 34 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34 and name CA)"
else:
   selection = "(chain A and resid 34 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34 and name C)"
else:
   selection = "(chain A and resid 34 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34 and name O)"
else:
   selection = "(chain A and resid 34 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34 and name CB)"
else:
   selection = "(chain A and resid 34 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34 and name CG)"
else:
   selection = "(chain A and resid 34 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34 and name SD)"
else:
   selection = "(chain A and resid 34 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 34 and name CE)"
else:
   selection = "(chain A and resid 34 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45 and name N)"
else:
   selection = "(chain A and resid 45 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45 and name CA)"
else:
   selection = "(chain A and resid 45 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45 and name C)"
else:
   selection = "(chain A and resid 45 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45 and name O)"
else:
   selection = "(chain A and resid 45 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45 and name CB)"
else:
   selection = "(chain A and resid 45 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45 and name CG)"
else:
   selection = "(chain A and resid 45 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45 and name CD1)"
else:
   selection = "(chain A and resid 45 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 45 and name CD2)"
else:
   selection = "(chain A and resid 45 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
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
   selection = selection + " or (chain A and resid 128 and name CG)"
else:
   selection = "(chain A and resid 128 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name CD)"
else:
   selection = "(chain A and resid 128 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name CE)"
else:
   selection = "(chain A and resid 128 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 128 and name NZ)"
else:
   selection = "(chain A and resid 128 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135 and name N)"
else:
   selection = "(chain A and resid 135 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135 and name CA)"
else:
   selection = "(chain A and resid 135 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135 and name C)"
else:
   selection = "(chain A and resid 135 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135 and name O)"
else:
   selection = "(chain A and resid 135 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135 and name CB)"
else:
   selection = "(chain A and resid 135 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135 and name CG)"
else:
   selection = "(chain A and resid 135 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135 and name CD1)"
else:
   selection = "(chain A and resid 135 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 135 and name CD2)"
else:
   selection = "(chain A and resid 135 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 136 and name CD)"
else:
   selection = "(chain A and resid 136 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name OE1)"
else:
   selection = "(chain A and resid 136 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 136 and name OE2)"
else:
   selection = "(chain A and resid 136 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 137 and name CG)"
else:
   selection = "(chain A and resid 137 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CD1)"
else:
   selection = "(chain A and resid 137 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CD2)"
else:
   selection = "(chain A and resid 137 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CE1)"
else:
   selection = "(chain A and resid 137 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CE2)"
else:
   selection = "(chain A and resid 137 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CZ)"
else:
   selection = "(chain A and resid 137 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name OH)"
else:
   selection = "(chain A and resid 137 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 143 and name CG)"
else:
   selection = "(chain A and resid 143 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 143 and name CD)"
else:
   selection = "(chain A and resid 143 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name N)"
else:
   selection = "(chain A and resid 144 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name CA)"
else:
   selection = "(chain A and resid 144 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name C)"
else:
   selection = "(chain A and resid 144 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name O)"
else:
   selection = "(chain A and resid 144 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name CB)"
else:
   selection = "(chain A and resid 144 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name CG)"
else:
   selection = "(chain A and resid 144 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name ND1)"
else:
   selection = "(chain A and resid 144 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name CD2)"
else:
   selection = "(chain A and resid 144 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name CE1)"
else:
   selection = "(chain A and resid 144 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 144 and name NE2)"
else:
   selection = "(chain A and resid 144 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name CE)"
else:
   selection = "(chain A and resid 160 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 160 and name NZ)"
else:
   selection = "(chain A and resid 160 and name NZ)"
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
   selection = selection + " or (chain A and resid 163 and name CG)"
else:
   selection = "(chain A and resid 163 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CD)"
else:
   selection = "(chain A and resid 163 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CE)"
else:
   selection = "(chain A and resid 163 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name NZ)"
else:
   selection = "(chain A and resid 163 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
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
   selection = selection + " or (chain A and resid 164 and name CG1)"
else:
   selection = "(chain A and resid 164 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name CG2)"
else:
   selection = "(chain A and resid 164 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 164 and name CD1)"
else:
   selection = "(chain A and resid 164 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 166 and name CD)"
else:
   selection = "(chain A and resid 166 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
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
   selection = selection + " or (chain A and resid 170 and name CG1)"
else:
   selection = "(chain A and resid 170 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CG2)"
else:
   selection = "(chain A and resid 170 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 170 and name CD1)"
else:
   selection = "(chain A and resid 170 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name N)"
else:
   selection = "(chain A and resid 174 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name CA)"
else:
   selection = "(chain A and resid 174 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name C)"
else:
   selection = "(chain A and resid 174 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name O)"
else:
   selection = "(chain A and resid 174 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name CB)"
else:
   selection = "(chain A and resid 174 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name CG)"
else:
   selection = "(chain A and resid 174 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name CD)"
else:
   selection = "(chain A and resid 174 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name OE1)"
else:
   selection = "(chain A and resid 174 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 174 and name OE2)"
else:
   selection = "(chain A and resid 174 and name OE2)"
pymol.cmd.select('sele', "element O and name OE2 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175 and name N)"
else:
   selection = "(chain A and resid 175 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175 and name CA)"
else:
   selection = "(chain A and resid 175 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175 and name C)"
else:
   selection = "(chain A and resid 175 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175 and name O)"
else:
   selection = "(chain A and resid 175 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175 and name CB)"
else:
   selection = "(chain A and resid 175 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175 and name CG)"
else:
   selection = "(chain A and resid 175 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175 and name CD1)"
else:
   selection = "(chain A and resid 175 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 175 and name CD2)"
else:
   selection = "(chain A and resid 175 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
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
   selection = selection + " or (chain A and resid 176 and name OG1)"
else:
   selection = "(chain A and resid 176 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 176 and name CG2)"
else:
   selection = "(chain A and resid 176 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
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
   selection = selection + " or (chain A and resid 178 and name CG)"
else:
   selection = "(chain A and resid 178 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CD1)"
else:
   selection = "(chain A and resid 178 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CD2)"
else:
   selection = "(chain A and resid 178 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CE1)"
else:
   selection = "(chain A and resid 178 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CE2)"
else:
   selection = "(chain A and resid 178 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name CZ)"
else:
   selection = "(chain A and resid 178 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 178 and name OH)"
else:
   selection = "(chain A and resid 178 and name OH)"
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
   selection = selection + " or (chain A and resid 181 and name CG1)"
else:
   selection = "(chain A and resid 181 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 181 and name CG2)"
else:
   selection = "(chain A and resid 181 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 182 and name OG1)"
else:
   selection = "(chain A and resid 182 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 182 and name CG2)"
else:
   selection = "(chain A and resid 182 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 183 and name SD)"
else:
   selection = "(chain A and resid 183 and name SD)"
pymol.cmd.select('sele', "element S and name SD ")
pymol.cmd.alter('sele', "vdw=3.25")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 183 and name CE)"
else:
   selection = "(chain A and resid 183 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 192 and name CG)"
else:
   selection = "(chain A and resid 192 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name OD1)"
else:
   selection = "(chain A and resid 192 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 192 and name OD2)"
else:
   selection = "(chain A and resid 192 and name OD2)"
pymol.cmd.select('sele', "element O and name OD2 ")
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
   selection = selection + " or (chain A and resid 198 and name CG)"
else:
   selection = "(chain A and resid 198 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name CD1)"
else:
   selection = "(chain A and resid 198 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 198 and name CD2)"
else:
   selection = "(chain A and resid 198 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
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
   selection = selection + " or (chain A and resid 279 and name N)"
else:
   selection = "(chain A and resid 279 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name CA)"
else:
   selection = "(chain A and resid 279 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name C)"
else:
   selection = "(chain A and resid 279 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name O)"
else:
   selection = "(chain A and resid 279 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name CB)"
else:
   selection = "(chain A and resid 279 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name CG)"
else:
   selection = "(chain A and resid 279 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name CD1)"
else:
   selection = "(chain A and resid 279 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name CD2)"
else:
   selection = "(chain A and resid 279 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name CE1)"
else:
   selection = "(chain A and resid 279 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name CE2)"
else:
   selection = "(chain A and resid 279 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 279 and name CZ)"
else:
   selection = "(chain A and resid 279 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name N)"
else:
   selection = "(chain A and resid 282 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name CA)"
else:
   selection = "(chain A and resid 282 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name C)"
else:
   selection = "(chain A and resid 282 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name O)"
else:
   selection = "(chain A and resid 282 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name CB)"
else:
   selection = "(chain A and resid 282 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name CG)"
else:
   selection = "(chain A and resid 282 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name ND1)"
else:
   selection = "(chain A and resid 282 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name CD2)"
else:
   selection = "(chain A and resid 282 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name CE1)"
else:
   selection = "(chain A and resid 282 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 282 and name NE2)"
else:
   selection = "(chain A and resid 282 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 285 and name N)"
else:
   selection = "(chain A and resid 285 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 285 and name CA)"
else:
   selection = "(chain A and resid 285 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 285 and name C)"
else:
   selection = "(chain A and resid 285 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 285 and name O)"
else:
   selection = "(chain A and resid 285 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 285 and name CB)"
else:
   selection = "(chain A and resid 285 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 285 and name SG)"
else:
   selection = "(chain A and resid 285 and name SG)"
pymol.cmd.select('sele', "element S and name SG ")
pymol.cmd.alter('sele', "vdw=3.25")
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
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name CD1)"
else:
   selection = "(chain A and resid 287 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 287 and name CD2)"
else:
   selection = "(chain A and resid 287 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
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
   selection = selection + " or (chain A and resid 9 and name N)"
else:
   selection = "(chain A and resid 9 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9 and name CA)"
else:
   selection = "(chain A and resid 9 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9 and name C)"
else:
   selection = "(chain A and resid 9 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9 and name O)"
else:
   selection = "(chain A and resid 9 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9 and name CB)"
else:
   selection = "(chain A and resid 9 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9 and name CG)"
else:
   selection = "(chain A and resid 9 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9 and name OD1)"
else:
   selection = "(chain A and resid 9 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 9 and name ND2)"
else:
   selection = "(chain A and resid 9 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10 and name N)"
else:
   selection = "(chain A and resid 10 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10 and name CA)"
else:
   selection = "(chain A and resid 10 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10 and name C)"
else:
   selection = "(chain A and resid 10 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10 and name O)"
else:
   selection = "(chain A and resid 10 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10 and name CB)"
else:
   selection = "(chain A and resid 10 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10 and name CG1)"
else:
   selection = "(chain A and resid 10 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 10 and name CG2)"
else:
   selection = "(chain A and resid 10 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11 and name N)"
else:
   selection = "(chain A and resid 11 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11 and name CA)"
else:
   selection = "(chain A and resid 11 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11 and name C)"
else:
   selection = "(chain A and resid 11 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11 and name O)"
else:
   selection = "(chain A and resid 11 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11 and name CB)"
else:
   selection = "(chain A and resid 11 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11 and name CG1)"
else:
   selection = "(chain A and resid 11 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 11 and name CG2)"
else:
   selection = "(chain A and resid 11 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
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
   selection = selection + " or (chain A and resid 17 and name N)"
else:
   selection = "(chain A and resid 17 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 17 and name CA)"
else:
   selection = "(chain A and resid 17 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 17 and name C)"
else:
   selection = "(chain A and resid 17 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 17 and name O)"
else:
   selection = "(chain A and resid 17 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 17 and name CB)"
else:
   selection = "(chain A and resid 17 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 18 and name CG)"
else:
   selection = "(chain A and resid 18 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name ND1)"
else:
   selection = "(chain A and resid 18 and name ND1)"
pymol.cmd.select('sele', "element N and name ND1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name CD2)"
else:
   selection = "(chain A and resid 18 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name CE1)"
else:
   selection = "(chain A and resid 18 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 18 and name NE2)"
else:
   selection = "(chain A and resid 18 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 129 and name CB)"
else:
   selection = "(chain A and resid 129 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129 and name CG)"
else:
   selection = "(chain A and resid 129 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129 and name CD1)"
else:
   selection = "(chain A and resid 129 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 129 and name CD2)"
else:
   selection = "(chain A and resid 129 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 137 and name CG)"
else:
   selection = "(chain A and resid 137 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CD1)"
else:
   selection = "(chain A and resid 137 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CD2)"
else:
   selection = "(chain A and resid 137 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CE1)"
else:
   selection = "(chain A and resid 137 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CE2)"
else:
   selection = "(chain A and resid 137 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name CZ)"
else:
   selection = "(chain A and resid 137 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 137 and name OH)"
else:
   selection = "(chain A and resid 137 and name OH)"
pymol.cmd.select('sele', "element O and name OH ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 138 and name N)"
else:
   selection = "(chain A and resid 138 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 138 and name CA)"
else:
   selection = "(chain A and resid 138 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 138 and name C)"
else:
   selection = "(chain A and resid 138 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 138 and name O)"
else:
   selection = "(chain A and resid 138 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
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
   selection = selection + " or (chain A and resid 141 and name CG)"
else:
   selection = "(chain A and resid 141 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name OD1)"
else:
   selection = "(chain A and resid 141 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 141 and name ND2)"
else:
   selection = "(chain A and resid 141 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name OE1)"
else:
   selection = "(chain A and resid 142 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 142 and name NE2)"
else:
   selection = "(chain A and resid 142 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 155 and name N)"
else:
   selection = "(chain A and resid 155 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 155 and name CA)"
else:
   selection = "(chain A and resid 155 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 155 and name C)"
else:
   selection = "(chain A and resid 155 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 155 and name O)"
else:
   selection = "(chain A and resid 155 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 155 and name CB)"
else:
   selection = "(chain A and resid 155 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 155 and name OG1)"
else:
   selection = "(chain A and resid 155 and name OG1)"
pymol.cmd.select('sele', "element O and name OG1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 155 and name CG2)"
else:
   selection = "(chain A and resid 155 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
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
   selection = selection + " or (chain A and resid 158 and name N)"
else:
   selection = "(chain A and resid 158 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 158 and name CA)"
else:
   selection = "(chain A and resid 158 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 158 and name C)"
else:
   selection = "(chain A and resid 158 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 158 and name O)"
else:
   selection = "(chain A and resid 158 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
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
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CD1)"
else:
   selection = "(chain A and resid 161 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CD2)"
else:
   selection = "(chain A and resid 161 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CE1)"
else:
   selection = "(chain A and resid 161 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CE2)"
else:
   selection = "(chain A and resid 161 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 161 and name CZ)"
else:
   selection = "(chain A and resid 161 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162 and name N)"
else:
   selection = "(chain A and resid 162 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162 and name CA)"
else:
   selection = "(chain A and resid 162 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162 and name C)"
else:
   selection = "(chain A and resid 162 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162 and name O)"
else:
   selection = "(chain A and resid 162 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162 and name CB)"
else:
   selection = "(chain A and resid 162 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162 and name CG1)"
else:
   selection = "(chain A and resid 162 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162 and name CG2)"
else:
   selection = "(chain A and resid 162 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 162 and name CD1)"
else:
   selection = "(chain A and resid 162 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.27")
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
   selection = selection + " or (chain A and resid 163 and name CG)"
else:
   selection = "(chain A and resid 163 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CD1)"
else:
   selection = "(chain A and resid 163 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CD2)"
else:
   selection = "(chain A and resid 163 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CE1)"
else:
   selection = "(chain A and resid 163 and name CE1)"
pymol.cmd.select('sele', "element C and name CE1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CE2)"
else:
   selection = "(chain A and resid 163 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 163 and name CZ)"
else:
   selection = "(chain A and resid 163 and name CZ)"
pymol.cmd.select('sele', "element C and name CZ ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270 and name N)"
else:
   selection = "(chain A and resid 270 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270 and name CA)"
else:
   selection = "(chain A and resid 270 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270 and name C)"
else:
   selection = "(chain A and resid 270 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270 and name O)"
else:
   selection = "(chain A and resid 270 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270 and name CB)"
else:
   selection = "(chain A and resid 270 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270 and name CG)"
else:
   selection = "(chain A and resid 270 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270 and name OD1)"
else:
   selection = "(chain A and resid 270 and name OD1)"
pymol.cmd.select('sele', "element O and name OD1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 270 and name ND2)"
else:
   selection = "(chain A and resid 270 and name ND2)"
pymol.cmd.select('sele', "element N and name ND2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
   selection = selection + " or (chain A and resid 278 and name N)"
else:
   selection = "(chain A and resid 278 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 278 and name CA)"
else:
   selection = "(chain A and resid 278 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 278 and name C)"
else:
   selection = "(chain A and resid 278 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 278 and name O)"
else:
   selection = "(chain A and resid 278 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 278 and name CB)"
else:
   selection = "(chain A and resid 278 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 278 and name CG1)"
else:
   selection = "(chain A and resid 278 and name CG1)"
pymol.cmd.select('sele', "element C and name CG1 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 278 and name CG2)"
else:
   selection = "(chain A and resid 278 and name CG2)"
pymol.cmd.select('sele', "element C and name CG2 ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
cmd.select("sele" , "chain A and DFV-1OK8 or chain A and SFV-1RER")
cmd.remove("!sele")
cmd.remove("not (alt ''+A)")
cmd.alter("all", "alt=''")
cmd.select("alignment_atoms_A", "DFV-1OK8///24+25+26+33+34+45+128+135+136+137+143+144+159+160+163+164+166+170+174+175+176+178+181+182+183+279+282+284+285+287/CA")
cmd.select("alignment_atoms_B", "SFV-1RER///8+9+10+17+18+33+127+129+130+131+137+138+141+142+145+146+148+151+155+156+157+158+161+162+163+270+273+275+276+278/CA")
cmd.select("motif_A", "DFV-1OK8///24+25+26+33+34+45+128+135+136+137+143+144+159+160+163+164+166+170+174+175+176+178+181+182+183+279+282+284+285+287/")
cmd.select("motif_B", "SFV-1RER///8+9+10+17+18+33+127+129+130+131+137+138+141+142+145+146+148+151+155+156+157+158+161+162+163+270+273+275+276+278/")
cmd.pair_fit("alignment_atoms_A", "alignment_atoms_B")
cmd.hide("lines", "all")
cmd.show("cartoon", "all")
cmd.color("wheat","DFV-1OK8")
cmd.color("grey","SFV-1RER")
cmd.color("ruby","alignment_atoms_A")
cmd.color("skyblue","alignment_atoms_B")
cmd.show("spheres","alignment_atoms_A")
cmd.show("spheres","alignment_atoms_B")
cmd.set("seq_view", "on")
