
class Conformation;

class Energy{

    double operator()(const Conformation& c) {return some_energy_function_of_conformation;}

};



//i===============================================================================


template <class Energy>
class Physical_System{
public:
    Energy m_energy_computer;

    Physical_System(){
        m_energy_computer = Energy();
    }

    // using conformations and energies
    void function(){
        Conformation c;
        double e = m_energy_computer()(c);
    }
    


};
