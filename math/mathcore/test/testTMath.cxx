#include <TMath.h>
#include <TError.h>

#include <array>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>
#include <string>
#include <cstring>
#include <typeinfo>

using std::cout, std::endl, std::vector, std::sort;

bool showVector = true;

template <typename T>
void testNormCross()
{
   //Float_t NormCross(const Float_t v1[3],const Float_t v2[3],Float_t out[3])

   T fv1[] = {1,2,3};
   T fv2[] = {4,5,6};
   T fout[3];

   std::string type;
   if ( strcmp( typeid(T).name(), "f" ) == 0 )
      type = "Float_t";
   else if ( strcmp( typeid(T).name(), "d" ) == 0 )
      type = "Double_t";
   else
      type = typeid(T).name();

   TMath::NormCross(fv1,fv2,fout);

   cout << "NormCross(const " << type << " v1[3],const "
   << type << " v2[3]," << type << " out[3]): out = ["
   << fout[0] << ", " << fout[1] << ", " << fout[2] << "]"
   << endl;
}

template <typename T>
bool testArrayDerivatives()
{
   bool failure = false;
   constexpr Long64_t n = 10;
   constexpr double h = 0.1;
   constexpr std::array<T, n> sa = {18, 47, 183, 98, 56, 74, 28, 75, 10, 89};
   T *gradient = TMath::Gradient(sa.size(), sa.data(), h);
   T *laplacian = TMath::Laplacian(sa.size(), sa.data(), h);

   // see https://en.wikipedia.org/wiki/Finite_difference_coefficient
   constexpr std::array<int, n> gradienta = {290, 825, 255, -635, -120, -140, 5, -90, 70, 790};
   // central differences are e.g. (sa[x-1] - 2* sa[x] + sa[x+1]) / h^2
   constexpr std::array<int, n> laplaciana = {43500, 10700, -22100, 4300, 6000, -6400, 9300, -11200, 14400, 40000};

   // test results
   for (Long64_t i = 0; i < n; i++) {
      if (gradient[i] != gradienta[i]) {
         Error("testArrayDerivatives", "For Gradient, different values found at i = %lld", i);
         failure = true;
      }

      // We have to allow a bit of rounding errors, because TMath internally computes in floating-point:
      if (abs(static_cast<int>(laplacian[i]) - laplaciana[i]) > 1) {
         Error("testArrayDerivatives", "For Laplacian, different values found at i = %lld.", i);
         std::cerr << laplacian[i] << " " << laplaciana[i] << "\n";
         failure = true;
      }
   }

   delete [] gradient;
   delete [] laplacian;

   return failure;
}

template <typename T, typename U>
void testArrayFunctions()
{
   using namespace TMath;
   const U n = 10;
   const U k = 3;
   U index[n];
   U is;

   T sa[n] = { 2, 55 ,23, 57, -9, 24, 6, 82, -4, 10};

   if ( showVector )
   {
      cout << "Vector a[] = {" << sa[0];
      for ( Int_t i = 1; i < n; ++i )
         cout << ", " << sa[i];
      cout << "}\n" << endl;
      showVector = false;
   }

   cout << "Min: a[" << LocMin(n, sa) << "] = " << MinElement(n, sa)
        << " Max: a[" << LocMax(n, sa) << "] = " << MaxElement(n, sa)
        << " Mean: " << Mean(n, sa)
        << " GeomMean: " << GeomMean(n, sa)
        << " RMS: " << RMS(n, sa)
        << " Median: " << Median(n, sa)
        << " KOrdStat(3): " << KOrdStat(n, sa, k)
        << endl;

   Sort(n, sa, index, kFALSE);
   cout << "Sorted a[] = {" << sa[index[0]];
   for ( Int_t i = 1; i < n; ++i )
      cout << ", " << sa[index[i]];
   cout << "}" << endl;

   sort(sa, sa+n);
   is = BinarySearch(n, sa, (T) 57);
   cout << "BinarySearch(n, a, 57) = " << is << "\n" << endl;
}

template <typename T>
void testIteratorFunctions()
{
   using namespace TMath;
   const Long64_t n = 10;
   vector<Int_t> index(n);
   Long64_t is;

   T tsa[n] = { 2, 55 ,23, 57, -9, 24, 6, 82, -4, 10};
   vector<T> sa(n);
   for ( int i = 0;  i < n; ++i ) sa[i] = tsa[i];

   if ( showVector )
   {
      cout << "\nVector a[] = {" << sa[0];
      for ( Int_t i = 1; i < n; ++i )
         cout << ", " << sa[i];
      cout << "}\n" << endl;
      showVector = false;
   }

   cout << "Min: " << *LocMin(sa.begin(), sa.end())
        << " Max: " << *LocMax(sa.begin(), sa.end())
        << " Mean: " << Mean(sa.begin(), sa.end())
        << " GeomMean: " << GeomMean(sa.begin(), sa.end())
        << " RMS: " << RMS(sa.begin(), sa.end())
        << endl;

   TMath::SortItr(sa.begin(), sa.end(), index.begin(), kFALSE);
   cout << "Sorted a[] = {" << sa[ index[0] ];
   for ( Int_t i = 1; i < n; ++i )
      cout << ", " << sa[ index[i] ];
   cout << "}" << endl;

   sort(&sa[0], &sa[0]+n);
   is = BinarySearch(n, &sa[0], (T) 57);
   cout << "BinarySearch(n, a, 57) = " << is << "\n" << endl;
}

template <typename T>
void testPoints(T x, T y)
{
   const Int_t n = 4;

   T dx[4] = {0, 0, 2, 2};
   T dy[4] = {0, 2, 2, 0};
   cout << "Point(" << x << "," << y << ") IsInside?: " << TMath::IsInside(x, y, n, dx, dy) << endl;
}

void testIsInsideInt()
{
   const Int_t n = 4;
   Int_t x[n] = {299, 41, 299, 558};
   Int_t y[n] = {531, 678, 825, 678};

   Double_t xd[n] = {299., 41., 299., 558.};
   Double_t yd[n] = {531., 678., 825., 678.};

   for (Int_t xp = 0; xp <= 600; ++xp) {
      for (Int_t yp = 500; yp <= 850; ++yp) {
         R__ASSERT(TMath::IsInside(xp, yp, n, x, y) ==
                   TMath::IsInside(static_cast<Double_t>(xp), static_cast<Double_t>(yp), n, xd, yd));
      }
   }
}

template <typename T>
void testPlane()
{
   T dp1[3] = {0,0,0};
   T dp2[3] = {1,0,0};
   T dp3[3] = {0,1,0};
   T dn[3];
   TMath::Normal2Plane(dp1, dp2, dp3, dn);
   cout << "Normal: ("
        << dn[0] << ", "
        << dn[1] << ", "
        << dn[2] << ")"
        << endl;
}

bool testMedian()
{
   // The two central elements must not be added in the integer type of the array
   const Int_t imax = std::numeric_limits<Int_t>::max();
   const Int_t ia[2] = {imax, imax - 2};
   const UInt_t ua[2] = {4000000000u, 4000000002u};
   const Double_t w[2] = {1, 1};
   bool failure = TMath::Median(2, ia) != imax - 1. || TMath::Median(2, ia, w) != imax - 1. ||
                  TMath::Median(2, ua) != 4000000001. || TMath::Median(2, ua, w) != 4000000001.;

   // ... nor be rounded to double before taking their mean
   const Long64_t la[2] = {1, 9007199254740993LL}; // 2^53 + 1
   const Long64_t neg[2] = {-3, 2};
   const Float_t fa[2] = {16777216.f, 16777218.f};
   failure |= TMath::Median(2, la) != 4503599627370497. || TMath::Median(2, la, w) != 4503599627370497. ||
              TMath::Median(2, neg) != -0.5 || TMath::Median(2, neg, w) != -0.5 || TMath::Median(2, fa) != 16777217.;

   // Odd number of elements, and more elements than fit in the index buffer on the stack
   const Int_t odd[3] = {5, 1, 3};
   vector<Int_t> many(102);
   std::iota(many.begin(), many.end(), 0);
   const vector<Double_t> wmany(many.size(), 1.);
   failure |= TMath::Median(3, odd) != 3 || TMath::Median(many.size(), many.data()) != 50.5 ||
              TMath::Median(many.size(), many.data(), wmany.data()) != 50.5;

   // Weights that are not finite, or whose sum is not, are rejected like negative ones
   const Double_t wnan[2] = {TMath::QuietNaN(), 1};
   const Double_t winf[2] = {TMath::Infinity(), 1};
   const Double_t wmax[2] = {1e308, 1e308};
   failure |= TMath::Median(2, ia, wnan) != 0 || TMath::Median(2, ia, winf) != 0 || TMath::Median(2, ia, wmax) != 0;

   if (failure)
      Error("testMedian", "Unexpected result for TMath::Median");
   return failure;
}

void testBreitWignerRelativistic()
{
  Double_t median = 5000;
  Double_t gamma = 100;
  Int_t nPoints = 10;
  Double_t xMinimum = 0; Double_t xMaximum = 10000;
  Double_t xStepSize = (xMaximum-xMinimum)/nPoints;

  for (Int_t i=0;i<=nPoints;i++) {
    Double_t currentX = xMinimum+i*xStepSize;
    cout << "BreitWignerRelativistic(" << currentX << "," << median << "," << gamma
         << ") = " << TMath::BreitWignerRelativistic(currentX, median, gamma) << endl;
  }
}

void testHalfSampleMode()
{
   // Let's compare the results with a completely independent implementation in MATLAB, see:
   // https://es.mathworks.com/matlabcentral/fileexchange/65579-ivim-model-fitting#functions_tab

   const long testdata_n = 50;
   double testdata[testdata_n] =
     {-1.8626292050574662, -1.2588261580948075, -1.2148747383283962, -0.88052174765194313, -0.85819166488158083,
      -0.70330273835955692,-0.62581680819121988, -0.60199237302865982, -0.056104207433014919, -0.048469532592846587,
      -0.045160899289979461, 0.00090904300338501276, 0.07801333189364168, 0.13270976192391337, 0.16400228933346139,
      0.20005259782423812, 0.63978982255456396, 0.67136185490980282, 0.68026440980784897, 0.7130887489094474,
      0.71656371678168229, 0.72363941257687625, 0.75056685823912761, 0.75558971232198124, 0.79884984432253403,
      0.8188843130575223, 0.83576827230628292, 0.84235396751558722, 0.85809047760873358, 0.89413700981004551,
      0.9040856696277757, 0.91910499099412069, 0.20717036575551762, 0.2161088542792593, 0.24097449144042737,
      0.24416261486911417, 0.36874321835120116, 0.37189144575412991, 0.3890935935298675, 0.40520928475289097,
      0.42184335741753576, 0.45308183033935723, 0.47769262360841214, 0.48905822724024939, 0.48979853918045224,
      0.53563861071255214, 0.61398403826022885, 0.62855905995409977, 0.92055153154640645, 0.9373728168229567};
   R__ASSERT(TMath::Abs(TMath::ModeHalfSample(testdata_n, testdata, nullptr) - 0.9198) < 1e-4);
   // Check equal weights is the same as no weights
   double testw[testdata_n]{}; // all equal zero weights
   R__ASSERT(TMath::ModeHalfSample(testdata_n, testdata, nullptr) ==
             TMath::ModeHalfSample(testdata_n, testdata, testw));

   const long testdata1_n = 5;
   unsigned short testdata1[testdata1_n] = {0, 2, 2, 1, 1};
   R__ASSERT(TMath::ModeHalfSample(testdata1_n, testdata1) == 1.);

   const long testdata2_n = 16;
   unsigned short testdata2[testdata2_n] = {0, 0, 2, 2, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2};
   R__ASSERT(TMath::ModeHalfSample(testdata2_n, testdata2) == 0.);

   const long testdata3_n = 4;
   double testdata3[testdata3_n] = {1, 2, 3, 3.25};
   R__ASSERT(TMath::ModeHalfSample(testdata3_n, testdata3) == (3 + 3.25) / 2.0);
   // Check that the low-n cases work as expected.
   R__ASSERT(TMath::ModeHalfSample(1, testdata3) == 1.);
   R__ASSERT(TMath::ModeHalfSample(2, testdata3) == 1.5);
   R__ASSERT(TMath::ModeHalfSample(3, testdata3) == 2.);
   R__ASSERT(TMath::ModeHalfSample(3, testdata3 + 1) == (3 + 3.25) / 2.0);

   const long testdata4_n = 10;
   unsigned short testdata4[testdata4_n] = {1, 1, 1, 1, 0, 0, 0, 2, 2, 2};
   R__ASSERT(TMath::ModeHalfSample(testdata4_n, testdata4) == 0.);

   const long testdata5_n = 18;
   unsigned short testdata5[testdata5_n] = {1, 1, 1, 1, 2, 2, 2, 0, 0, 0, 2, 2, 2, 2, 2, 2, 2, 2};
   R__ASSERT(TMath::ModeHalfSample(testdata5_n, testdata5) == 2.);

   // Test now with real weights
   const long testdata6_n = 4;
   short testdata6[testdata6_n] = {-1, 2, 3, 5};
   double weightdata6[testdata6_n] = {2, 3, 1, 6};
   R__ASSERT(TMath::ModeHalfSample(testdata6_n, testdata6, weightdata6) == 5);
   R__ASSERT(TMath::ModeHalfSample(2, testdata6, weightdata6) == TMath::Mean(2, testdata6, weightdata6));

   // Test now with real weights and duplicates
   const long testdata7_n = 5;
   short testdata7[testdata7_n] = {-1, 2, 3, 5, -1};
   double weightdata7[testdata7_n] = {2, 3, 1, 6, 5};
   R__ASSERT(TMath::ModeHalfSample(testdata7_n, testdata7, weightdata7) == -1);
}

template <typename T>
bool testMovingFunctions()
{
   const Long64_t n = 6;
   const T a[n] = {1, 2, 4, 8, 16, 32};
   const Double_t w[n] = {1, 0, 1, 0, 1, 0};
   const Double_t untouched = -1;
   bool failure = false;

   using Func_t = void (*)(Long64_t, const T *, Long64_t, Double_t *, const Double_t *);
   auto check = [&](const char *what, Func_t func, Long64_t k, const Double_t *weights,
                    const vector<Double_t> &expected) {
      vector<Double_t> out(n, untouched);
      func(n, a, k, out.data(), weights);
      for (Long64_t i = 0; i < n; ++i) {
         const bool bothNaN = std::isnan(out[i]) && std::isnan(expected[i]);
         if (!bothNaN && !(std::abs(out[i] - expected[i]) <= 1e-12)) {
            Error("testMovingFunctions", "Unexpected result for %s, k = %lld at i = %lld", what, k, i);
            failure = true;
         }
      }
   };

   // Odd window: centred on each element and truncated at the edges
   check("MovMean", TMath::MovMean, 3, nullptr, {1.5, 7. / 3, 14. / 3, 28. / 3, 56. / 3, 24});
   check("MovMedian", TMath::MovMedian, 3, nullptr, {1.5, 2, 4, 8, 16, 24});
   // Even window: two elements to the left, one to the right
   check("MovMean", TMath::MovMean, 4, nullptr, {1.5, 7. / 3, 3.75, 7.5, 15, 56. / 3});
   check("MovMedian", TMath::MovMedian, 4, nullptr, {1.5, 2, 3, 6, 12, 16});
   // Trivial window and window larger than the array
   check("MovMean", TMath::MovMean, 1, nullptr, {1, 2, 4, 8, 16, 32});
   check("MovMedian", TMath::MovMedian, 1, nullptr, {1, 2, 4, 8, 16, 32});
   check("MovMean", TMath::MovMean, 100, nullptr, vector<Double_t>(n, 10.5));
   check("MovMedian", TMath::MovMedian, 100, nullptr, vector<Double_t>(n, 6));
   // The weights must follow the window
   check("weighted MovMean", TMath::MovMean, 3, w, {1, 2.5, 4, 10, 16, 16});
   check("weighted MovMedian", TMath::MovMedian, 3, w, {1, 2.5, 4, 10, 16, 16});
   // A window without any weight has no defined mean or median
   const Double_t nan = TMath::QuietNaN();
   const Double_t wzero[n] = {1, 0, 0, 0, 1, 1};
   check("zero-weight MovMean", TMath::MovMean, 3, wzero, {1, 1, nan, 16, 24, 24});
   check("zero-weight MovMedian", TMath::MovMedian, 3, wzero, {1, 1, nan, 16, 24, 24});
   // Invalid window lengths or weights: the output must be left untouched
   const Double_t wneg[n] = {1, 1, 1, -1, 1, 1};
   const Double_t wnan[n] = {1, 1, 1, 1, 1, nan};
   const Double_t winf[n] = {1, TMath::Infinity(), 1, 1, 1, 1};
   const Double_t wmax[n] = {1e308, 1, 1, 1, 1, 1e308};
   check("MovMean", TMath::MovMean, 0, nullptr, vector<Double_t>(n, untouched));
   check("MovMedian", TMath::MovMedian, -1, nullptr, vector<Double_t>(n, untouched));
   check("negative-weight MovMean", TMath::MovMean, 3, wneg, vector<Double_t>(n, untouched));
   check("negative-weight MovMedian", TMath::MovMedian, 3, wneg, vector<Double_t>(n, untouched));
   check("NaN-weight MovMean", TMath::MovMean, 3, wnan, vector<Double_t>(n, untouched));
   check("NaN-weight MovMedian", TMath::MovMedian, 3, wnan, vector<Double_t>(n, untouched));
   check("infinite-weight MovMean", TMath::MovMean, 3, winf, vector<Double_t>(n, untouched));
   check("infinite-weight MovMedian", TMath::MovMedian, 3, winf, vector<Double_t>(n, untouched));
   check("overflowing-weight MovMean", TMath::MovMean, 3, wmax, vector<Double_t>(n, untouched));
   check("overflowing-weight MovMedian", TMath::MovMedian, 3, wmax, vector<Double_t>(n, untouched));

   return failure;
}

bool testMovingEdgeCases()
{
   bool failure = false;
   const Double_t a[2] = {3, 5};
   Double_t out[2] = {-1, -1};

   // Nothing to do for an empty array, and null pointers are rejected
   TMath::MovMean(0, a, 3, out);
   TMath::MovMedian(0, a, 3, out);
   TMath::MovMean<Double_t>(2, nullptr, 3, out);
   TMath::MovMedian<Double_t>(2, nullptr, 3, out);
   TMath::MovMean(2, a, 3, nullptr);
   TMath::MovMedian(2, a, 3, nullptr);
   failure |= out[0] != -1 || out[1] != -1;

   // Single element
   TMath::MovMean(1, a, 3, out);
   TMath::MovMedian(1, a, 3, out + 1);
   failure |= out[0] != 3 || out[1] != 3;

   // Windows with more elements than fit in the index buffer of TMath::Median on the stack
   const Long64_t n = 300;
   vector<Double_t> many(n), mean(n), median(n);
   std::iota(many.begin(), many.end(), 0.);
   TMath::MovMean(n, many.data(), 201, mean.data());
   TMath::MovMedian(n, many.data(), 201, median.data());
   failure |= mean[0] != 50 || median[0] != 50 || mean[150] != 150 || median[150] != 150 || mean[299] != 249 ||
              median[299] != 249;

   if (failure)
      Error("testMovingEdgeCases", "Unexpected result for TMath::MovMean or TMath::MovMedian");
   return failure;
}

bool testMode()
{
   const int a[6] = {3, 3, 1, 2, 1, 1};
   const int tie[4] = {5, 5, 2, 2}; // the smallest of the most frequent values wins
   const double d[5] = {0.5, -1.5, 0.5, 2., -1.5};
   const Long64_t big[3] = {9007199254740993LL, 1, 9007199254740993LL}; // not representable as double

   const bool failure = TMath::Mode(6, a) != 1 || TMath::Mode(4, tie) != 2 || TMath::Mode(1, a) != 3 ||
                        TMath::Mode(5, d) != -1.5 || TMath::Mode(3, big) != 9007199254740993LL ||
                        TMath::Mode(0, a) != 0;
   if (failure)
      Error("testMode", "Unexpected result for TMath::Mode");
   return failure;
}

int main()
{
   // TODO: Warning, many tests don't yet return any success or failure information,
   // so don't trust that they will be red.
   bool failure = false;

   cout << "Starting tests on TMath..." << endl;

   cout << "\nNormCross tests: " << endl;

   testNormCross<Float_t>();
   testNormCross<Double_t>();

   cout << "\nArray functions tests: " << endl;

   testArrayFunctions<Short_t,Long64_t>();
   testArrayFunctions<Int_t,Long64_t>();
   testArrayFunctions<Float_t,Long64_t>();
   testArrayFunctions<Double_t,Long64_t>();
   testArrayFunctions<Double_t,Int_t>();
   testArrayFunctions<Long_t,Long64_t>();
   testArrayFunctions<Long64_t,Long64_t>();

   cout << "\nArray derivative tests: " << endl;

   failure |= testArrayDerivatives<Int_t>();
   failure |= testArrayDerivatives<Float_t>();
   failure |= testArrayDerivatives<Double_t>();
   failure |= testArrayDerivatives<Long_t>();
   failure |= testArrayDerivatives<Long64_t>();

   cout << "\nMedian tests: " << endl;

   failure |= testMedian();

   cout << "\nIterator functions tests: " << endl;

   testIteratorFunctions<Short_t>();
   testIteratorFunctions<Int_t>();
   testIteratorFunctions<Float_t>();
   testIteratorFunctions<Double_t>();
   testIteratorFunctions<Long_t>();
   testIteratorFunctions<Long64_t>();

   cout << "\nPoint functions tests: " << endl;

   testPoints<Double_t>(1.3, 0.5);
   testPoints<Float_t>(-0.2, 1.7);
   testPoints<Int_t>(1, 1);
   testIsInsideInt();

   cout << "\nPLane functions tests: " << endl;

   testPlane<Double_t>();
   testPlane<Float_t>();

   cout << "\nBreitWignerRelativistic tests: " << endl;

   testBreitWignerRelativistic();

   cout << "\nHalfSampleMode tests: " << endl;
   testHalfSampleMode();

   cout << "\nMoving mean and median tests: " << endl;

   failure |= testMovingFunctions<Short_t>();
   failure |= testMovingFunctions<Int_t>();
   failure |= testMovingFunctions<UInt_t>();
   failure |= testMovingFunctions<Float_t>();
   failure |= testMovingFunctions<Double_t>();
   failure |= testMovingFunctions<Long64_t>();
   failure |= testMovingEdgeCases();

   cout << "\nMode tests: " << endl;

   failure |= testMode();

   return failure ? 1 : 0;
}
