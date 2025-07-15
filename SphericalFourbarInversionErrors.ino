/* SphericalFourbarInversionErrors.ino
 * Arduino C++ version converted from Julia  
 *  
 * Returns:
 *  median(E_K)   / median(E_K)   = 1.000000
 *  median(E_inv) / median(E_K)   = 2.760505
 *  median(E_svd) / median(E_K)   = 5.385165
 *  
 *  With an ESP32-C3 (SeeedStudio XIAO series)
 */

#include <ArduinoEigen.h>
using namespace Eigen;

// Set a small N for Uno, larger (e.g., 101) for ESP32
const int N = 100;    // Adjust for your microcontroller

const float PI_ = 3.1415926535;

// Geometry
const float a1 = 3, a2 = 3, a3 = 3, a4 = 3;
const float epsilon = 2 * PI_ / 180.0;
const float scale = 100.0;

const float alpha1 = PI_/4, alpha2 = PI_/2, alpha3 = 3*PI_/8, alpha4 = 5*PI_/8;

// Normalize a Vector3f (returns a copy)
Vector3f normalize(const Vector3f& v) {
  float n = v.norm();
  return n == 0.0f ? v : v / n;
}

// Homogeneous transforms (column-major, for direct multiplication)
Matrix4f Hx(float theta) {
  Matrix4f M = Matrix4f::Identity();
  M(1,1) = cos(theta);  M(1,2) = -sin(theta);
  M(2,1) = sin(theta);  M(2,2) =  cos(theta);
  return M;
}
Matrix4f Hz(float alpha) {
  Matrix4f M = Matrix4f::Identity();
  M(0,0) = cos(alpha);  M(0,1) = -sin(alpha);
  M(1,0) = sin(alpha);  M(1,1) =  cos(alpha);
  return M;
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

void setup() {
  Serial.begin(9600);
  while (!Serial);  
  delay(1000);
  Serial.println("Spherical Fourbar Inversion Errors");

  float theta1[N];
  for (int i = 0; i < N; ++i)
    theta1[i] = 1.0 + (PI_ - epsilon) + (2 * epsilon) * i / (N - 1);

  float E_inv[N], E_K[N], E_svd[N];

  for (int i = 0; i < N; ++i) {
    // Compute all transforms
    Matrix4f H_theta1 = Hx(theta1[i]);
    Matrix4f H_theta2, H_theta3, H_theta4;
    // Calculate theta2 and theta3 (as in Python/Matlab)
    float A = (cos(alpha1)*sin(alpha2)*sin(alpha4)*cos(theta1[i]) - sin(alpha1)*sin(alpha2)*cos(alpha4));
    float B = -sin(alpha2)*sin(alpha4)*sin(theta1[i]);
    float C = (cos(alpha3) - cos(alpha1)*cos(alpha2)*cos(alpha4))
            - sin(alpha1)*cos(alpha2)*sin(alpha4)*cos(theta1[i]);
    float theta2 = atan2(B, A) + acos(C / sqrt(A*A + B*B));

    float A2 = (sin(alpha1)*sin(alpha3)*cos(alpha4)*cos(theta1[i]) - cos(alpha1)*sin(alpha3)*sin(alpha4));
    float B2 = sin(alpha1)*sin(alpha3)*sin(theta1[i]);
    float C2 = (cos(alpha2) - cos(alpha1)*cos(alpha3)*cos(alpha4))
             - sin(alpha1)*cos(alpha3)*sin(alpha4)*cos(theta1[i]);
    float theta3 = atan2(B2, A2) - acos(C2 / sqrt(A2*A2 + B2*B2));

    float theta4 = 0.0;

    H_theta2 = Hx(theta2);
    H_theta3 = Hx(theta3);
    H_theta4 = Hx(theta4);

    Matrix4f H_alpha1 = Hz(alpha1);
    Matrix4f H_alpha2 = Hz(alpha2);
    Matrix4f H_alpha3 = Hz(alpha3);
    Matrix4f H_alpha4 = Hz(alpha4);

    // Points (as columns)
    Vector4f pA(a1, 0, 0, 1);
    Vector4f pB = H_theta1 * H_alpha1 * Vector4f(a1, 0, 0, 1);
    Vector4f pC = H_theta1 * H_alpha1 * H_theta2 * H_alpha2 * Vector4f(a2, 0, 0, 1);
    Vector4f pD = H_theta4 * H_alpha4 * Vector4f(a4, 0, 0, 1);
    Vector3f ptO = Vector3f(0, 0, 0);

    Vector3f sA = normalize(Vector3f(pA(0), pA(1), pA(2)) - ptO);
    Vector3f sB = normalize(Vector3f(pB(0), pB(1), pB(2)) - ptO);
    Vector3f sC = normalize(Vector3f(pC(0), pC(1), pC(2)) - ptO);
    Vector3f sD = normalize(Vector3f(pD(0), pD(1), pD(2)) - ptO);

    float theta1p = 1.0;

    // ----- K method -----
    Vector3f crossBC = sB.cross(sC);
    float dot_BC_A = crossBC.dot(sA);
    float dot_BC_D = crossBC.dot(sD);
    Vector3f vec = (dot_BC_A * theta1p / dot_BC_D) * sD;

    // ----- INV method -----
    Matrix3f A_mat;
    A_mat.row(0) = sD.cross(sB);
    A_mat.row(1) = sC.cross(sD);
    A_mat.row(2) = sB.cross(sC);
    Vector3f B_vec(0, 0, sB.cross(sC).dot(sA));
    Vector3f omega_inv = A_mat.colPivHouseholderQr().solve(B_vec);

    Vector3f B_inv = A_mat * omega_inv;
    Vector3f e_inv = B_inv - B_vec;
    E_inv[i] = scale * e_inv.norm();

    // K error
    Vector3f e_K = A_mat * vec - B_vec;
    E_K[i] = scale * e_K.norm();

    // SVD method (if available/RAM permits)
    JacobiSVD<Matrix3f> svd(A_mat, ComputeThinU | ComputeThinV);
    Vector3f Cv = svd.matrixU().transpose() * B_vec;
    for (int j = 0; j < 3; ++j) Cv(j) /= svd.singularValues()(j);
    Vector3f B_svd = A_mat * (svd.matrixV() * Cv);
    Vector3f e_svd = B_svd - B_vec;
    E_svd[i] = scale * e_svd.norm();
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
