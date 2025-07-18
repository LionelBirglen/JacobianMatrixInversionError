/* Spatial3UPUInversionErrors.ino
 * Arduino C++ version converted from Matlab
 *  
 * Returns:
 * median(E_K)   / median(E_K)   = 1.000000
 * median(E_inv) / median(E_K)   = 1.015793
 * median(E_svd) / median(E_K)   = 3163431.000000
 *  
 *  With an ESP32-C3 (SeeedStudio XIAO series)
 */




#include <ArduinoEigen.h>
using namespace Eigen;

const int N = 20;  // Increase for ESP32
const int ntype = 2;
const float PI_ = 3.141592653589793f;

const float epsilon = 0.0001f;
const float xoffset = 0.1f;
const float yoffset = 0.1f;

const float r_base = 1.0f;
const float r_platform = 0.6f;
const float sing_position = 0.0f;

// Output structure
struct InverseKinResult {
  Matrix<float,3,3> Ai;
  Matrix<float,3,3> Bi;
};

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


InverseKinResult inverseKinematics(float r_base, float r_platform, const Vector3f& P) {
  InverseKinResult result;
  float ang[3] = {0.0f, 2.0f*PI_/3.0f, 4.0f*PI_/3.0f};

  // Ai (base)
  for (int i=0; i<3; ++i) {
    result.Ai(i,0) = r_base * cos(ang[i]);
    result.Ai(i,1) = r_base * sin(ang[i]);
    result.Ai(i,2) = 0.0f;
  }

  // Bi_rel (platform)
  float Bi_rel[3][3];
  for (int i=0; i<3; ++i) {
    Bi_rel[i][0] = r_platform * cos(ang[i]);
    Bi_rel[i][1] = r_platform * sin(ang[i]);
    Bi_rel[i][2] = 0.0f;
  }

  // Bi (platform in world)
  for (int i=0; i<3; ++i) {
    for (int j=0; j<3; ++j) {
      result.Bi(i,j) = P(j) + Bi_rel[i][j];
    }
  }
  return result;
}

void setup() {
  Serial.begin(9600);
  while (!Serial);  
  delay(1000);
  Serial.println("Spatial 3-UPU Inversion Errors");

  float E_inv[N], E_K[N], E_svd[N];

  for (int i = 0; i < N; ++i) {
    float x = xoffset + 1.0f;
    float y = yoffset + 1.0f;
    float z = sing_position - epsilon/2 + epsilon * i / (N - 1);

    Vector3f P(x, y, z);
    InverseKinResult sols = inverseKinematics(r_base, r_platform, P);

    // Leg vectors
    Vector3f s1 = sols.Bi.row(0).transpose() - sols.Ai.row(0).transpose();
    Vector3f s2 = sols.Bi.row(1).transpose() - sols.Ai.row(1).transpose();
    Vector3f s3 = sols.Bi.row(2).transpose() - sols.Ai.row(2).transpose();

    // ----- INV method -----
    Matrix3f A;
    A.row(0) = s1;
    A.row(1) = s2;
    A.row(2) = s3;
    Matrix3f B = Matrix3f::Identity();

    Matrix3f Ainv = A.inverse();
    Matrix3f B_inv = A * Ainv * B;
    Matrix3f e_inv = B_inv - B;
    E_inv[i] = e_inv.norm();

    // ----- K method -----
    Vector3f cross23 = s2.cross(s3);
    Vector3f cross31 = s3.cross(s1);
    Vector3f cross12 = s1.cross(s2);
    float denom = cross12.dot(s3);
    Matrix3f A_K;
    A_K.col(0) = cross23 / denom;
    A_K.col(1) = cross31 / denom;
    A_K.col(2) = cross12 / denom;

    Matrix3f e_K = A * A_K - B;
    E_K[i] = e_K.norm();

    // ----- SVD Method -----
    JacobiSVD<Matrix3f> svd(A, ComputeThinU | ComputeThinV);
    Vector3f S = svd.singularValues();
    Matrix3f Um = svd.matrixU();
    Matrix3f Vm = svd.matrixV();
    Matrix3f Cm = Matrix3f::Zero();
    for (int d=0; d<3; ++d)
      Cm(d,d) = (S(d) != 0.0f) ? (Um.col(d).dot(B.col(d)) / S(d)) : 0.0f;

    Matrix3f B_svd = A * (Vm * Cm);
    Matrix3f e_svd = B_svd - B;
    E_svd[i] = e_svd.norm();

//    // Print error values for this step
//    Serial.print("i="); Serial.print(i);
//    Serial.print(", z="); Serial.print(z, 8);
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
