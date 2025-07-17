/* spherical3RRRInversionErrors.ino
 * Arduino C++ version converted from Matlab
 *  
 * Returns:
 *  median(E_K)   / median(E_K)   = 1.000000
 *  median(E_inv) / median(E_K)   = 1.009207
 *  median(E_svd) / median(E_K)   = 32374840.000000
 *  
 *  With an ESP32-C3 (SeeedStudio XIAO series)
 */

#include <ArduinoEigen.h>
using namespace Eigen;

const int N = 100; 
const int ntype = 2;
const float PI_ = 3.141592f;


const float epsilon = 5.0f * PI_ / 180.0f;
const float alpha1 = 135.0f * PI_ / 180.0f;
const float alpha2 = 90.0f * PI_ / 180.0f;
const float sing_position = -65.27f * PI_ / 180.0f;

const float alpha = PI_ - acos(sqrt(2.0f / 3.0f));
const float beta  = acos(sqrt(2.0f / 3.0f));

Vector3f normalize(const Vector3f& v) {
  float n = v.norm();
  return n == 0.0f ? v : v / n;
}

float median(float arr[], int n) {
  float tmp[n];
  memcpy(tmp, arr, n * sizeof(float)); // Copy so as not to modify original
  std::nth_element(tmp, tmp + n / 2, tmp + n);
  if (n % 2 == 1) {
    return tmp[n / 2];
  } else {
    std::nth_element(tmp, tmp + n / 2 - 1, tmp + n);
    return 0.5f * (tmp[n / 2] + tmp[n / 2 - 1]);
  }
}

void setup() {
  Serial.begin(9600);
  while (!Serial);
  delay(1500);
  Serial.println("Spherical 3-RRR Inversion Errors Computation");

  // Input trajectory
  float phi_traj[N];
  for (int i = 0; i < N; ++i)
    phi_traj[i] = sing_position + epsilon * i / (N - 1);

  // Arrays for error norms
  float E_inv[N], E_K[N], E_svd[N];

  int k = 2;
  for (int i = 0; i < N; ++i) {
    float gamma = alpha1;
    float delta = alpha2;

    // Fixed base axes
    Matrix<float, 3, 3> u;
    for (int j = 0; j < 3; ++j) {
      float az = j * 2 * PI_ / 3.0f;
      Vector3f tmp(sin(alpha) * cos(az), sin(alpha) * sin(az), cos(alpha));
      u.col(j) = normalize(tmp);
    }

    // Platform axes before orientation
    Matrix<float, 3, 3> v0;
    for (int j = 0; j < 3; ++j) {
      float az = j * 2 * PI_ / 3.0f;
      Vector3f tmp(sin(beta) * cos(az), sin(beta) * sin(az), cos(beta));
      v0.col(j) = normalize(tmp);
    }

    // Platform orientation (ZYX Euler: phi, theta=0, psi=0)
    float phi = phi_traj[i];
    float theta = 0, psi = 0;
    Matrix3f Rz, Ry, Rx;
    Rz << cos(phi), -sin(phi), 0,
    sin(phi),  cos(phi), 0,
    0,        0,        1;
    Ry << cos(theta), 0, sin(theta),
    0,         1, 0,
    -sin(theta), 0, cos(theta);
    Rx << 1, 0, 0,
    0, cos(psi), -sin(psi),
    0, sin(psi),  cos(psi);
    Matrix3f R = Rz * Ry * Rx;
    Matrix<float, 3, 3> v = R * v0;

    // Generate all 8 configurations (±1 per leg)
    int configs[8][3];
    for (int sol_idx = 0; sol_idx < 8; ++sol_idx) {
      for (int j = 0; j < 3; ++j) {
        configs[sol_idx][j] = ( ((sol_idx >> (2 - j)) & 1) == 1 ) ? +1 : -1;
      }
    }

    // Solve all assembly modes
    Matrix<float, 3, 3> w;
    int sol_idx = k;
    for (int j = 0; j < 3; ++j) {
      Vector3f a = u.col(j);
      float alphab = gamma;
      Vector3f b = v.col(j);
      float betab = delta;

      float cth = a.dot(b);
      float sth2 = 1.0f - cth * cth;
      if (sth2 < 1e-12f) {
        w.col(j) = Vector3f(NAN, NAN, NAN);
        continue;
      }
      float l1 = (cos(alphab) - cos(betab) * cth) / sth2;
      float l2 = (cos(betab) - cos(alphab) * cth) / sth2;
      float x = 1.0f - l1 * l1 - l2 * l2 - 2.0f * l1 * l2 * cth;
      if (x < 0.0f) {
        w.col(j) = Vector3f(NAN, NAN, NAN);
        continue;
      }
      float l3 = sqrt(x) / sqrt(sth2);
      Vector3f n = a.cross(b);
      n = normalize(n);
      Vector3f w1 = normalize(l1 * a + l2 * b + l3 * n);
      Vector3f w2 = normalize(l1 * a + l2 * b - l3 * n);

      w.col(j) = (configs[sol_idx][j] == +1) ? w1 : w2;
    }

    // Assign variable names
    Vector3f u1 = u.col(0), u2 = u.col(1), u3 = u.col(2);
    Vector3f v1 = v.col(0), v2 = v.col(1), v3 = v.col(2);
    Vector3f w1 = w.col(0), w2 = w.col(1), w3 = w.col(2);

    // ---- INV method ----
    Matrix3f A;
    A.row(0) = w1.cross(v1).transpose();
    A.row(1) = w2.cross(v2).transpose();
    A.row(2) = w3.cross(v3).transpose();

    Matrix3f B = Matrix3f::Zero();
    B(0, 0) = w1.cross(u1).dot(v1);
    B(1, 1) = w2.cross(u2).dot(v2);
    B(2, 2) = w3.cross(u3).dot(v3);

    // inv
    Matrix3f Ainv = A.inverse();
    Matrix3f B_inv = A * Ainv * B;
    Matrix3f e_inv = B_inv - B;
    E_inv[i] = e_inv.norm();

    // ---- K method ----
    Vector3f sA1 = -u1, sB1 = -w1, sC1 = -v1;
    Vector3f sA2 = -u2, sB2 = -w2, sC2 = -v2;
    Vector3f sA3 = -u3, sB3 = -w3, sC3 = -v3;

    Vector3f s1 = (sB2.cross(sC2)).cross(sB3.cross(sC3)).normalized();
    Vector3f s2 = (sB3.cross(sC3)).cross(sB1.cross(sC1)).normalized();
    Vector3f s3 = (sB1.cross(sC1)).cross(sB2.cross(sC2)).normalized();

    Vector3f col1 = (sB1.cross(sC1).dot(sA1) / sB1.cross(sC1).dot(s1)) * s1;
    Vector3f col2 = (sB2.cross(sC2).dot(sA2) / sB2.cross(sC2).dot(s2)) * s2;
    Vector3f col3 = (sB3.cross(sC3).dot(sA3) / sB3.cross(sC3).dot(s3)) * s3;

    Matrix3f A_K;
    A_K.col(0) = col1;
    A_K.col(1) = col2;
    A_K.col(2) = col3;

    Matrix3f e_K = A * A_K - B;
    E_K[i] = e_K.norm();

    // ---- SVD method ----
    JacobiSVD<Matrix3f> svd(A, ComputeThinU | ComputeThinV);
    Matrix3f C = svd.matrixU().transpose() * B;
    Matrix3f C_scaled;
    for (int j = 0; i < 3; ++i)
      C_scaled(j) = C(j) / svd.singularValues()(j);
    Matrix3f B_svd = A * (svd.matrixV() * C_scaled);
    Matrix3f e_svd = B_svd - B;
    E_svd[i] = e_svd.norm();

    // Print error values for this step
    //    Serial.print("i="); Serial.println(i);
    //    Serial.print(", phi="); Serial.print(phi, 6);
    //    Serial.print(", E_inv="); Serial.print(E_inv[i], 8);
    //    Serial.print(", E_K="); Serial.print(E_K[i], 8);
    //    Serial.print(", E_svd="); Serial.println(E_svd[i], 8);
    //    delay(10);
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

void loop() {}
