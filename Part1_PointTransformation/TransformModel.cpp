#include "TransformModel.h"
#include <Eigen/Dense>
#include <iostream>
#include <cmath>

// ==================== Affine 변환 모델 구현부 ====================

// Affine 파라미터 추정: (x, y) → (x', y')로의 선형 변환 매개변수 6개 추정
AffineParams AffineModel::Estimate(const std::vector<PointPair>& modelPoints) {
    size_t N = modelPoints.size();
    if (N < 3) {
        std::cerr << "[Error] 최소 3개의 대응점이 필요합니다." << std::endl;
        return {};
    }

    Eigen::MatrixXd A(2 * N, 6);   // 변환식의 계수 행렬
    Eigen::VectorXd L(2 * N);      // 목표값 벡터

    for (size_t i = 0; i < N; ++i) {
        const auto& pt1 = modelPoints[i].img1;
        const auto& pt2 = modelPoints[i].img2;

        // x' = ax + by + c
        A(2 * i, 0) = pt1.x;
        A(2 * i, 1) = pt1.y;
        A(2 * i, 2) = 1;
        A(2 * i, 3) = 0;
        A(2 * i, 4) = 0;
        A(2 * i, 5) = 0;

        // y' = dx + ey + f
        A(2 * i + 1, 0) = 0;
        A(2 * i + 1, 1) = 0;
        A(2 * i + 1, 2) = 0;
        A(2 * i + 1, 3) = pt1.x;
        A(2 * i + 1, 4) = pt1.y;
        A(2 * i + 1, 5) = 1;

        L(2 * i)     = pt2.x;
        L(2 * i + 1) = pt2.y;
    }

    // 최소자승 해 계산 (AᵀA)⁻¹AᵀL
    Eigen::VectorXd X = (A.transpose() * A).ldlt().solve(A.transpose() * L);

    AffineParams params;
    params.a = X(0); params.b = X(1); params.c = X(2);
    params.d = X(3); params.e = X(4); params.f = X(5);

    return params;
}

// Affine 변환 적용 함수
Point2D AffineModel::Transform(const Point2D& pt, const AffineParams& params) {
    double xNew = params.a * pt.x + params.b * pt.y + params.c;
    double yNew = params.d * pt.x + params.e * pt.y + params.f;
    return { xNew, yNew };
}

// ==================== Homography 변환 모델 구현부 ====================

namespace {
// Hartley 정규화 행렬: 점들의 중심을 원점으로 옮기고 평균 거리를 sqrt(2)로 맞춤.
// 영상좌표(수천 px)를 그대로 쓰면 -x*x' 항 때문에 정규방정식 조건수가 1e17 수준이 되어
// double 정밀도로 해가 불안정해짐.
Eigen::Matrix3d NormalizationMatrix(const std::vector<Point2D>& pts) {
    double cx = 0.0, cy = 0.0;
    for (const auto& p : pts) { cx += p.x; cy += p.y; }
    cx /= pts.size();
    cy /= pts.size();
    double meanDist = 0.0;
    for (const auto& p : pts) meanDist += std::sqrt((p.x - cx) * (p.x - cx) + (p.y - cy) * (p.y - cy));
    meanDist /= pts.size();
    const double s = (meanDist > 0.0) ? std::sqrt(2.0) / meanDist : 1.0;
    Eigen::Matrix3d T;
    T << s, 0, -s * cx,
         0, s, -s * cy,
         0, 0, 1;
    return T;
}

Point2D ApplyT(const Eigen::Matrix3d& T, const Point2D& p) {
    // T는 아핀(마지막 행 0 0 1)이므로 동차 나눗셈 불필요
    return { T(0, 0) * p.x + T(0, 1) * p.y + T(0, 2),
             T(1, 0) * p.x + T(1, 1) * p.y + T(1, 2) };
}
} // namespace

// Homography 파라미터 추정: 3x3 행렬로 표현되는 projective 변환 (정규화 DLT)
HomographyMatrix HomographyModel::Estimate(const std::vector<PointPair>& modelPoints) {
    size_t N = modelPoints.size();
    if (N < 4) {
        std::cerr << "[Error] 최소 4개의 대응점이 필요합니다." << std::endl;
        return {};
    }

    std::vector<Point2D> src, dst;
    for (const auto& pp : modelPoints) { src.push_back(pp.img1); dst.push_back(pp.img2); }
    const Eigen::Matrix3d T1 = NormalizationMatrix(src);
    const Eigen::Matrix3d T2 = NormalizationMatrix(dst);

    Eigen::MatrixXd A(2 * N, 8);   // h11~h32까지 8개의 파라미터
    Eigen::VectorXd b(2 * N);

    for (size_t i = 0; i < N; ++i) {
        const Point2D p1 = ApplyT(T1, src[i]);
        const Point2D p2 = ApplyT(T2, dst[i]);

        // x' = (h1*x + h2*y + h3) / (h7*x + h8*y + 1)
        A(2 * i, 0) = p1.x;
        A(2 * i, 1) = p1.y;
        A(2 * i, 2) = 1;
        A(2 * i, 3) = 0;
        A(2 * i, 4) = 0;
        A(2 * i, 5) = 0;
        A(2 * i, 6) = -p1.x * p2.x;
        A(2 * i, 7) = -p1.y * p2.x;
        b(2 * i) = p2.x;

        // y' = (h4*x + h5*y + h6) / (h7*x + h8*y + 1)
        A(2 * i + 1, 0) = 0;
        A(2 * i + 1, 1) = 0;
        A(2 * i + 1, 2) = 0;
        A(2 * i + 1, 3) = p1.x;
        A(2 * i + 1, 4) = p1.y;
        A(2 * i + 1, 5) = 1;
        A(2 * i + 1, 6) = -p1.x * p2.y;
        A(2 * i + 1, 7) = -p1.y * p2.y;
        b(2 * i + 1) = p2.y;
    }

    // 최소자승 해: 정규방정식 대신 QR로 직접 풀어 조건수 제곱을 피함
    Eigen::VectorXd h = A.colPivHouseholderQr().solve(b);

    Eigen::Matrix3d Hn;
    Hn << h(0), h(1), h(2),
          h(3), h(4), h(5),
          h(6), h(7), 1.0;

    // 정규화 해제: H = T2^-1 * Hn * T1, 마지막 원소를 1로 맞춤
    Eigen::Matrix3d Hd = T2.inverse() * Hn * T1;
    if (Hd(2, 2) != 0.0) Hd /= Hd(2, 2);

    HomographyMatrix H;
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            H.h[r][c] = Hd(r, c);

    return H;
}

// Homography 변환 적용 함수
Point2D HomographyModel::Transform(const Point2D& pt, const HomographyMatrix& H) {
    double x = pt.x, y = pt.y;
    double denom = H.h[2][0] * x + H.h[2][1] * y + H.h[2][2];

    if (denom == 0.0) {
        std::cerr << "[Warning] 나눗셈 0 오류 발생, 원본 좌표 반환." << std::endl;
        return pt;
    }

    double xNew = (H.h[0][0] * x + H.h[0][1] * y + H.h[0][2]) / denom;
    double yNew = (H.h[1][0] * x + H.h[1][1] * y + H.h[1][2]) / denom;
    return { xNew, yNew };
}

// ==================== RMSE 계산기 구현부 ====================

// Affine 모델 RMSE 계산
double ErrorCalculator::ComputeRMSEAffine(const std::vector<PointPair>& points, const AffineParams& params) {
    double totalError = 0.0;
    for (const auto& pair : points) {
        Point2D pred = AffineModel::Transform(pair.img1, params);
        double dx = pred.x - pair.img2.x;
        double dy = pred.y - pair.img2.y;
        totalError += dx * dx + dy * dy;
    }
    return std::sqrt(totalError / points.size());
}

// Homography 모델 RMSE 계산
double ErrorCalculator::ComputeRMSEHomography(const std::vector<PointPair>& points, const HomographyMatrix& H) {
    double totalError = 0.0;
    for (const auto& pair : points) {
        Point2D pred = HomographyModel::Transform(pair.img1, H);
        double dx = pred.x - pair.img2.x;
        double dy = pred.y - pair.img2.y;
        totalError += dx * dx + dy * dy;
    }
    return std::sqrt(totalError / points.size());
}
