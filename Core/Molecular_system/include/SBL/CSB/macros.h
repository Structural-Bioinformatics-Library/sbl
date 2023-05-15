#pragma once

#define DECLARE_AND_ACCESS(NAME,TYPE) \
  private:                            \
  TYPE NAME##_;                       \
public:                               \
const TYPE& NAME() const{             \
  return NAME##_;                     \
}                                     \
TYPE& NAME(){                         \
  return NAME##_;                     \
}

#define SET_AND_GET_STATIC(NAME,TYPE)           \
  void set_##NAME(const TYPE& v) {              \
    s_##NAME = v;                               \
  }                                             \
  const TYPE& get_##NAME() const{               \
    return s_##NAME;                            \
  }                                             \

#define DECLARE_STATIC(NAME,TYPE)               \
  static TYPE s_##NAME;                         \


#define SET_AND_GET(NAME,TYPE)    \
  void set_##NAME(const TYPE& v) {  \
    m_##NAME = v;                     \
  }                               \
  const TYPE& get_##NAME() const{   \
    return m_##NAME;                  \
  }                               \

#define NO_CHARGE 66
#define NO_FLOAT std::numeric_limits<double>::max()
