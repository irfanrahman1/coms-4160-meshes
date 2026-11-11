#include "per_corner_normals.h"
#include "triangle_area_normal.h"
// Hint:
#include "vertex_triangle_adjacency.h"
#include <iostream>
#include <cmath>

void per_corner_normals(
  const Eigen::MatrixXd & V,
  const Eigen::MatrixXi & F,
  const double corner_threshold,
  Eigen::MatrixXd & N)
{
  N = Eigen::MatrixXd::Zero(F.rows()*3,3);
  ////////////////////////////////////////////////////////////////////////////
  // Add your code here:
    std::vector<std::vector<int> > VF;
    vertex_triangle_adjacency(F, V.rows(), VF);

    // area normal of every face
    Eigen::MatrixXd FN(F.rows(), 3);
    for (int i = 0; i < F.rows(); i++) {
        Eigen::RowVector3d a = V.row(F(i,0));
        Eigen::RowVector3d b = V.row(F(i,1));
        Eigen::RowVector3d c = V.row(F(i,2));
        FN.row(i) = triangle_area_normal(a, b, c);
    }

    double min_dot = cos(corner_threshold * M_PI / 180.0);

    for (int i = 0; i < F.rows(); i++) {
        Eigen::RowVector3d ni = FN.row(i).normalized();
        for (int j = 0; j < 3; j++) {
            int v = F(i,j);
            Eigen::RowVector3d sum(0,0,0);
            for (int k = 0; k < VF[v].size(); k++) {
                int f = VF[v][k];
                Eigen::RowVector3d nf = FN.row(f);
                if (ni.dot(nf.normalized()) > min_dot) {
                    sum += nf;
                }
            }
            N.row(i*3 + j) = sum.normalized();
        }
    }
  ////////////////////////////////////////////////////////////////////////////
}
