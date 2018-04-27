import pymol
from pymol.cgo import *

from pymol.vfont import plain

cgolist = None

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
cmd.select("sele" , "chain A and DFV-1OK8 or chain A and TBEV-1URZ")
cmd.remove("!sele")
cmd.remove("not (alt ''+A)")
cmd.alter("all", "alt=''")
cmd.select("alignment_atoms_A", "DFV-1OK8///126+195+197+199+200+201+205+209+257+268+269+272/CA")
cmd.select("alignment_atoms_B", "TBEV-1URZ///128+196+198+200+201+202+212+216+261+272+273+276/CA")
cmd.select("motif_A", "DFV-1OK8///126+195+197+199+200+201+205+209+257+268+269+272/")
cmd.select("motif_B", "TBEV-1URZ///128+196+198+200+201+202+212+216+261+272+273+276/")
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
