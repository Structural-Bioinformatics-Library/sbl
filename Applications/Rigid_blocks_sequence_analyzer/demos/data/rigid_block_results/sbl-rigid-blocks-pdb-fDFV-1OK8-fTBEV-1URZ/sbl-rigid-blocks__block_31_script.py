import pymol
from pymol.cgo import *

from pymol.vfont import plain

cgolist = None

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
   selection = selection + " or (chain A and resid 370 and name N)"
else:
   selection = "(chain A and resid 370 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370 and name CA)"
else:
   selection = "(chain A and resid 370 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370 and name C)"
else:
   selection = "(chain A and resid 370 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370 and name O)"
else:
   selection = "(chain A and resid 370 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370 and name CB)"
else:
   selection = "(chain A and resid 370 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370 and name CG)"
else:
   selection = "(chain A and resid 370 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370 and name CD)"
else:
   selection = "(chain A and resid 370 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370 and name OE1)"
else:
   selection = "(chain A and resid 370 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 370 and name OE2)"
else:
   selection = "(chain A and resid 370 and name OE2)"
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
   selection = selection + " or (chain A and resid 314 and name N)"
else:
   selection = "(chain A and resid 314 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CA)"
else:
   selection = "(chain A and resid 314 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name C)"
else:
   selection = "(chain A and resid 314 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name O)"
else:
   selection = "(chain A and resid 314 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CB)"
else:
   selection = "(chain A and resid 314 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CG)"
else:
   selection = "(chain A and resid 314 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CD1)"
else:
   selection = "(chain A and resid 314 and name CD1)"
pymol.cmd.select('sele', "element C and name CD1 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CD2)"
else:
   selection = "(chain A and resid 314 and name CD2)"
pymol.cmd.select('sele', "element C and name CD2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name NE1)"
else:
   selection = "(chain A and resid 314 and name NE1)"
pymol.cmd.select('sele', "element N and name NE1 ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CE2)"
else:
   selection = "(chain A and resid 314 and name CE2)"
pymol.cmd.select('sele', "element C and name CE2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CE3)"
else:
   selection = "(chain A and resid 314 and name CE3)"
pymol.cmd.select('sele', "element C and name CE3 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CZ2)"
else:
   selection = "(chain A and resid 314 and name CZ2)"
pymol.cmd.select('sele', "element C and name CZ2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CZ3)"
else:
   selection = "(chain A and resid 314 and name CZ3)"
pymol.cmd.select('sele', "element C and name CZ3 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 314 and name CH2)"
else:
   selection = "(chain A and resid 314 and name CH2)"
pymol.cmd.select('sele', "element C and name CH2 ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name N)"
else:
   selection = "(chain A and resid 315 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name CA)"
else:
   selection = "(chain A and resid 315 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name C)"
else:
   selection = "(chain A and resid 315 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name O)"
else:
   selection = "(chain A and resid 315 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name CB)"
else:
   selection = "(chain A and resid 315 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name CG)"
else:
   selection = "(chain A and resid 315 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name CD)"
else:
   selection = "(chain A and resid 315 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name CE)"
else:
   selection = "(chain A and resid 315 and name CE)"
pymol.cmd.select('sele', "element C and name CE ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 315 and name NZ)"
else:
   selection = "(chain A and resid 315 and name NZ)"
pymol.cmd.select('sele', "element N and name NZ ")
pymol.cmd.alter('sele', "vdw=2.9")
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
   selection = selection + " or (chain A and resid 375 and name N)"
else:
   selection = "(chain A and resid 375 and name N)"
pymol.cmd.select('sele', "element N and name N ")
pymol.cmd.alter('sele', "vdw=3.05")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375 and name CA)"
else:
   selection = "(chain A and resid 375 and name CA)"
pymol.cmd.select('sele', "element C and name CA ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375 and name C)"
else:
   selection = "(chain A and resid 375 and name C)"
pymol.cmd.select('sele', "element C and name C ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375 and name O)"
else:
   selection = "(chain A and resid 375 and name O)"
pymol.cmd.select('sele', "element O and name O ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375 and name CB)"
else:
   selection = "(chain A and resid 375 and name CB)"
pymol.cmd.select('sele', "element C and name CB ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375 and name CG)"
else:
   selection = "(chain A and resid 375 and name CG)"
pymol.cmd.select('sele', "element C and name CG ")
pymol.cmd.alter('sele', "vdw=3.27")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375 and name CD)"
else:
   selection = "(chain A and resid 375 and name CD)"
pymol.cmd.select('sele', "element C and name CD ")
pymol.cmd.alter('sele', "vdw=3.16")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375 and name OE1)"
else:
   selection = "(chain A and resid 375 and name OE1)"
pymol.cmd.select('sele', "element O and name OE1 ")
pymol.cmd.alter('sele', "vdw=2.8")
pymol.cmd.rebuild()
pymol.cmd.delete('sele')
if ('selection' in locals() or 'selection' in globals()) and selection != None:
   selection = selection + " or (chain A and resid 375 and name NE2)"
else:
   selection = "(chain A and resid 375 and name NE2)"
pymol.cmd.select('sele', "element N and name NE2 ")
pymol.cmd.alter('sele', "vdw=3.05")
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
cmd.select("alignment_atoms_A", "DFV-1OK8///335+338+339+350+352+353+356+358+368+370+371+376+379/CA")
cmd.select("alignment_atoms_B", "TBEV-1URZ///340+343+344+356+358+359+362+364+373+375+376+381+384/CA")
cmd.select("motif_A", "DFV-1OK8///335+338+339+350+352+353+356+358+368+370+371+376+379/")
cmd.select("motif_B", "TBEV-1URZ///340+343+344+356+358+359+362+364+373+375+376+381+384/")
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
