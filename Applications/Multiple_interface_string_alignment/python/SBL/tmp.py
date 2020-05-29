
// MISA ie chain based on interface residues / Intervor
//i===============================================================================
// 1. build MISA
// 2. color it
template<MSAligner>
class MISA{

-> Intervor parser

};

// Abstraction of the colored MISA
//i===============================================================================
class Colored_chain{

// types
 public:
 typedef std::pair<char,color> Colored_char;
 typedef std::list<Colored_char> Colored_chain;

// operations

}

// The colored_MISA specializes MISA by adding a color to each character.
// To do so, one needs a ColorEngine
template <ColorEngine>
class Colored_MISA : public MISA{


 // OPerations
void doit(){

    // Apply the color engine to each line
 for line in lines:
    colored_line = ColorEngine(line)

};

// Individual colorings
//i===============================================================================
// Now, let us define the various ColorEngines
class SSE_coloring{
};
class BSA_coloring{
};
class Delta_ASA_coloring{
};

class B_factor_coloring{
};


// sbl-multiple-interface-string-alignment.py : chef d'orchestre
//i===============================================================================
// Main program
// 1. build MISA ... without colors
MISA = MISA_chainid_group_Processor()

// 2. color it
MISA_SSE = Colored_MISA(MISA, SSE_coloring);
MISA_BSA = Colored_MISA(MISA, BSA_coloring);
