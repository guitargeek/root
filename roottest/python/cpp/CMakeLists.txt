if(pyroot)
  ROOTTEST_ADD_TEST(cpp
                    MACRO PyROOT_cpptests.py)

  ROOTTEST_ADD_TEST(advanced
                    MACRO PyROOT_advancedtests.py)
endif()
