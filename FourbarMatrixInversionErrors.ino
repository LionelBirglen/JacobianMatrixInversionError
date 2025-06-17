/* FourbarMatrixInversionErrors.ino
 * Arduino C++ version converted from Julia  
 *  
 * Returns:
 *  median(E_K)   / median(E_K)   = 1.000000
 *  median(E_inv) / median(E_K)   = 32.000000
 *  median(E_svd) / median(E_K)   = 3257.648438
 *  
 *  With an ESP32-C3 (SeeedStudio XIAO series)
 */

#include <ArduinoEigen.h>
using namespace Eigen;
#include <algorithm>

const float PI_ = 3.1415926535;
const int N = 100; 

// Geometry
const float a = 1.0, b = 2.0, c = 1.5, d = 2.5;
const float epsilon = 5 * PI_ / 180.0;

Matrix3f Lambda;
Matrix2f E;
Vector2f x, y;
Vector3f xiA;

// Utility for zeta(r, s)
Vector3f zeta(const Vector2f& r, const Vector2f& s) {
  Vector3f z;
  z << s, s.transpose() * E * r;
  return z;
}

float norm2(const Vector3f& v) {
  return sqrt(v(1)*v(1) + v(2)*v(2));
}

float median(float arr[], int n) {
    float tmp[n];
    memcpy(tmp, arr, n * sizeof(float)); // Copy so as not to modify original
    std::nth_element(tmp, tmp + n/2, tmp + n);
    if (n % 2 == 1) {
        return tmp[n/2];
    } else {
        std::nth_element(tmp, tmp + n/2 - 1, tmp + n);
        return 0.5f * (tmp[n/2] + tmp[n/2 - 1]);
    }
}

void setupMatrices() {
  Lambda << 0,1,0,
            0,0,1,
            1,0,0;
  E << 0,-1,
       1, 0;
  x << 1,0;
  y << 0,1;
  xiA << 1,0,0;
}

void setup() {
  Serial.begin(9600);
  while (!Serial);  
  delay(1000);
  Serial.println("Fourbar Matrix Inversion Error");

  setupMatrices();

  float E_inv[N], E_svd[N], E_K[N];

  for (int idx = 0; idx < N; ++idx) {
    float thetaA = PI_ - epsilon + (2 * epsilon) * idx / (N - 1);

    float Ab = 2 * b * (a * cos(thetaA) - d);
    float Bb = 2 * b * a * sin(thetaA);
    float Cb = c*c - a*a - b*b - d*d + 2*a*d*cos(thetaA);
    float denominator = sqrt(Ab*Ab + Bb*Bb);
    float thetaB = atan2(Bb, Ab) - acos(Cb / denominator);

    Vector2f ptA(0, 0);
    Vector2f ptB(a*cos(thetaA), a*sin(thetaA));
    Vector2f ptD(d, 0);
    Vector2f ptC = ptB + b * Vector2f(cos(thetaB), sin(thetaB));

    Vector2f r1 = ptD - ptA;
    Vector3f z1 = zeta(r1, x);
    Vector3f z2 = zeta(r1, y);
    Vector2f rBC = ptC - ptB;
    Vector2f sBC = rBC / rBC.norm();
    Vector2f r3 = ptB - ptA;
    Vector3f z3 = zeta(r3, sBC);

    Matrix3f Z;
    Z << z1, z2, z3;
    Matrix3f A = Z.transpose() * Lambda;
    float b3 = z3.transpose() * Lambda * xiA;
    Vector3f B_vec; B_vec << 0, 0, b3;

    // inv method
    Vector3f B_inv = A * (A.inverse() * B_vec);
    Vector3f e_inv = B_inv - B_vec;
    E_inv[idx] = norm2(e_inv);

    // svd method (using Eigen's JacobiSVD)
    JacobiSVD<Matrix3f> svd(A, ComputeThinU | ComputeThinV);
    Vector3f C = svd.matrixU().transpose() * B_vec;
    Vector3f C_scaled;
    for (int i = 0; i < 3; ++i)
      C_scaled(i) = C(i) / svd.singularValues()(i);
    Vector3f B_svd = A * (svd.matrixV() * C_scaled);
    Vector3f e_svd = B_svd - B_vec;
    E_svd[idx] = norm2(e_svd);

    // K method
    Vector3f cross_z1z2 = z1.cross(z2);
    Matrix3f K = (cross_z1z2 * z3.transpose()) / (cross_z1z2.transpose() * z3);
    Vector3f e_K = A * (Lambda.transpose() * K * Lambda * xiA) - B_vec;
    E_K[idx] = norm2(e_K);
  }

  // Compute medians
  float med_E_inv = median(E_inv, N);
  float med_E_svd = median(E_svd, N);
  float med_E_K   = median(E_K, N);

  Serial.print("median(E_K)   / median(E_K)   = ");
  Serial.println(med_E_K / med_E_K, 6);
  Serial.print("median(E_inv) / median(E_K)   = ");
  Serial.println(med_E_inv / med_E_K, 6);
  Serial.print("median(E_svd) / median(E_K)   = ");
  Serial.println(med_E_svd / med_E_K, 6);
}

void loop() {
  // Do nothing
}
