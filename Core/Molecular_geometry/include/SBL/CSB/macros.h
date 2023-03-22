#pragma once

#define DECLARE_AND_ACCESS(NAME,TYPE) \
private: \
  TYPE NAME##_;\
public: \
  const TYPE& NAME() const{ \
    return NAME##_; \
  } \
  TYPE& NAME(){ \
    return NAME##_; \
  }

#define NO_CHARGE 66
#define NO_FLOAT std::numeric_limits<double>::max()
