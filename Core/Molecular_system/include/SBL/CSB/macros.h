#pragma once

#define DECLARE_AND_ACCESS(NAME,TYPE) \
  private:                            \
  TYPE NAME##_;                       \
public:                               \
/*!                                   \
 * \brief Get the value of NAME       \
 * \return The value of NAME          \
 */                                   \
const TYPE& NAME() const{             \
  return NAME##_;                     \
}                                     \
/*!                                   \
 * \brief Set the value of NAME       \
 * \param value The new value of NAME \
 */                                   \
TYPE& NAME(){                         \
  return NAME##_;                     \
}

#define DECLARE_SET_AND_ACCESS(NAME,TYPE,VALUE) \
  private:                            \
  TYPE NAME##_ = VALUE;               \
public:                               \
/*!                                   \
 * \brief Get the value of NAME       \
 * \return The value of NAME          \
 */                                   \
const TYPE& NAME() const{             \
  return NAME##_;                     \
}                                     \
/*!                                   \
 * \brief Set the value of NAME       \
 * \param value The new value of NAME \
 */                                   \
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
