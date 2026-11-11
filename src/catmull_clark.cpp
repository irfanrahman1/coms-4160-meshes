#include "catmull_clark.h"
#include <unordered_map>
#include <utility>
#include <functional>

void catmull_clark(
  const Eigen::MatrixXd & V,
  const Eigen::MatrixXi & F,
  const int num_iters,
  Eigen::MatrixXd & SV,
  Eigen::MatrixXi & SF)
{
  ////////////////////////////////////////////////////////////////////////////
  // Replace with your code here:
  if (num_iters <= 0) {
    SV = V;
    SF = F;
    return;
  }

  int nV = V.rows();
  int nF = F.rows();

  // face points
  Eigen::MatrixXd FP(nF, 3);
  for (int i = 0; i < nF; i++) {
    FP.row(i) = (V.row(F(i,0)) + V.row(F(i,1)) + V.row(F(i,2)) + V.row(F(i,3))) / 4.0;
  }

  // find all edges, edge (a,b) gets the key small*nV + big
  // E = the 2 vertices of each edge, EF = the 2 faces next to each edge
  std::unordered_map<int, int> edge_id;
  Eigen::MatrixXi E(nF * 4, 2);
  Eigen::MatrixXi EF(nF * 4, 2);
  int nE = 0;
  for (int i = 0; i < nF; i++) {
    for (int j = 0; j < 4; j++) {
      int a = F(i,j);
      int b = F(i,(j+1)%4);
      if (a > b) {
        int temp = a;
        a = b;
        b = temp;
      }
      int key = a * nV + b;
      if (edge_id.find(key) == edge_id.end()) {
        edge_id[key] = nE;
        E(nE,0) = a;
        E(nE,1) = b;
        EF(nE,0) = i;
        nE++;
      } else {
        EF(edge_id[key],1) = i;
      }
    }
  }

  // edge points
  Eigen::MatrixXd EP(nE, 3);
  for (int e = 0; e < nE; e++) {
    EP.row(e) = (V.row(E(e,0)) + V.row(E(e,1)) + FP.row(EF(e,0)) + FP.row(EF(e,1))) / 4.0;
  }

  // for each vertex add up the nearby face points and edge midpoints
  Eigen::MatrixXd Fsum = Eigen::MatrixXd::Zero(nV, 3);
  Eigen::MatrixXd Rsum = Eigen::MatrixXd::Zero(nV, 3);
  Eigen::VectorXi n = Eigen::VectorXi::Zero(nV);
  for (int i = 0; i < nF; i++) {
    for (int j = 0; j < 4; j++) {
      Fsum.row(F(i,j)) += FP.row(i);
      n(F(i,j)) += 1;
    }
  }
  for (int e = 0; e < nE; e++) {
    Eigen::RowVector3d mid = (V.row(E(e,0)) + V.row(E(e,1))) / 2.0;
    Rsum.row(E(e,0)) += mid;
    Rsum.row(E(e,1)) += mid;
  }

  // new vertex list: moved old vertices, then face points, then edge points
  Eigen::MatrixXd newV(nV + nF + nE, 3);
  for (int v = 0; v < nV; v++) {
    Eigen::RowVector3d Favg = Fsum.row(v) / n(v);
    Eigen::RowVector3d Ravg = Rsum.row(v) / n(v);
    Eigen::RowVector3d P = V.row(v);
    newV.row(v) = (Favg + 2.0 * Ravg + (n(v) - 3) * P) / n(v);
  }
  for (int i = 0; i < nF; i++) {
    newV.row(nV + i) = FP.row(i);
  }
  for (int e = 0; e < nE; e++) {
    newV.row(nV + nF + e) = EP.row(e);
  }

  // each old quad becomes 4 new quads
  Eigen::MatrixXi newF(nF * 4, 4);
  for (int i = 0; i < nF; i++) {
    for (int k = 0; k < 4; k++) {
      int c = F(i,k);
      int next = F(i,(k+1)%4);
      int prev = F(i,(k+3)%4);

      int key_next;
      if (c < next) {
        key_next = c * nV + next;
      } else {
        key_next = next * nV + c;
      }

      int key_prev;
      if (c < prev) {
        key_prev = c * nV + prev;
      } else {
        key_prev = prev * nV + c;
      }

      int e_next = edge_id[key_next];
      int e_prev = edge_id[key_prev];
      newF.row(i*4 + k) << c, nV + nF + e_next, nV + i, nV + nF + e_prev;
    }
  }

  catmull_clark(newV, newF, num_iters - 1, SV, SF);
  ////////////////////////////////////////////////////////////////////////////
}
