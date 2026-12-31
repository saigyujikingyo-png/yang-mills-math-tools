# 从有序积到缩放密度和平均熵

沿用 [H1–3](README.md) 与 [R12](Rows.md)。角距写成 \(\theta(h)=\arccos\Re h\)。所有密度均相对概率 Haar。

## 1　高表示的统一上端

再给所有原边，只留一条长边上记录未读取的中心键。在两种几何中均至少留下 \(b/2\) 根，同一直线上的这些键没有共面耦合。给其它键后它们独立，每根密度正比于 \(e^{w\cdot x}\)，\(|w|\le6\beta\)。对单根取 \(F=\pi_j(x),\ M=EF\)。令 \(J_i\) 为左乘方向 \(e_i\) 的对数密度得分。Haar 分部给
\[
 E(\textstyle\sum_i u_iJ_i)^2
      =|u|^2 E(w\cdot x)\le6\beta|u|^2,\qquad
 E[J_i(F-M)v]=-d\pi_j(e_i)Mv .
\]
对单位向量 \(v\) 用这三列的 Gram 上端，有
\[
 \lambda_j\|Mv\|^2\le6\beta(1-\|Mv\|^2).
\]
这也适用于逆读。固定因子是酉矩阵，积核再平均仍有
\[
 \|E_o\pi_j(H)\|_{\rm op}\le(1+\lambda_j/(6\beta))^{-b/4}
                   \le C_\ell(1+js)^{-\ell}                       \tag{D1}
\]
于每个固定 \(\ell\) 和充分大 \(b\)。后一式将 \(\lfloor b/4\rfloor\) 次幂展开，留固定阶与常数项，用 \(s^2=b/\beta\)。热核系数为 \(e^{-\lambda_jt/2}I\)，有同一上端。这里不需要 \(s\) 有正下端。

设 \(B_j=E_o\pi_j(H)-e^{-\lambda_jt/2}I\)。结合 R12 和 D1 取两上端几何平均，按需增大 \(\ell\)，得
\[
 E\|B_j\|_{\rm HS,norm}\le C_{\ell,A} n^{-1/8}(1+js)^{-\ell}.
\]
Peter–Weyl 反演中的第 \(j\) 项为 \(d_j\operatorname{Tr}[\pi_j(h)^*B_j]\)。取 \(m\) 次单位方向导数后，其上确界至多 \(d_j^2 j^m\|B_j\|_{\rm HS,norm}\)。因此
\[
 E\|\nabla^m(p-k_t)\|_\infty
 \le C_{A,m} n^{-1/8}\sum_{j\ge1}(j+1)^2 j^m(1+js)^{-m-5}
 \le C_{A,m} b^{-1/96}s^{-3-m}.
\]
这证明 H2。D1 使所用反演可在每个固定导数阶绝对求和。

## 2　真实条件律对数的下端

由 [Law 的 LD2–3](../physical-perimeter287/Law.md)，应用到上述至少 \(b/2\) 根自由键，然后用 Cauchy 混合额外条件，得到
\[
    p(h)\le C_A s^{-3},\qquad
    p(x)\ge c_A s^3 p(h)^2 e^{-C_A\operatorname{dist}(x,h)^2/s^2}.   \tag{D2}
\]
若 \(s>1\) 只需按 \(s\le\sqrt A\) 调整常数。写
\(R_o=E_o[\theta(H)^2/s^2]\)。角半径 \(\sqrt{2(1+R_o)}\,s\) 的球中条件质量至少一半，体积至多 \(Cs^3(1+R_o)^{3/2}\)。在球内取密度至少为平均值的一点代入 D2 得
\[
           |\log(s^3p(x))|
             \le C_A(1+R_o+\theta(x)^2/s^2).                       \tag{D3}
\]
这是随机中心的代价。P2 和 \(\theta\le(\pi/2)|1-H|\) 给 \(ER_o^2\le E\theta(H)^4/s^4\le C_A\)。

热核也满足 D2。为免另用小时间双向热核定理，可取 \(N\) 个独立单键，密度正比于 \(e^{(N/t)\Re x}\)。固定 \(t>0\)，在李对数坐标中放大 \(\sqrt{N/t}\)，由 \(1-\cos\theta\ge2\theta^2/\pi^2\) 和体元 \((\sin\theta/\theta)^2\) 得到标准三维 Gaussian 及各固定阶矩的收敛。一次表示系数为 \(I-\lambda_j t I/(2N)+o_j(N^{-1})\)，奇项由对称性消失。取 \(N\) 次积后由 D1 同法的可和上端可一致反演到 \(k_t\)。LD2 的代价为 \(C\theta(z)^2/t\)，峰值积分给 D2 的对应式，令 \(N\to\infty\) 即可。又
\[
 E_{k_t}\Re h=e^{-3t/2},\qquad
 E_{k_t}(\Re h)^2=(1+3 e^{-4t})/4 ,
\]
第二式由基本表示的张量平方分解。故 \(E_{k_t}|1-h|^4=O_A(t^2)\)，相应的 D3 取 \(R_o=O_A(1)\)。

## 3　两向熵

取 \(r=b^{1/768}\)。在角半径 \(rs\) 球内用 H2 和体积，在外用上述两份四阶矩。得
\[
 E\|p-k_t\|_1\le C_A (r^3 b^{-1/96}+r^{-4})
                     \le C_A b^{-1/192}.
\]
由 D3 和真实四阶矩，
\[
 E\int(p+k_t)|\log p-\log k_t|^2\le C_A .
\]
在记录和 Haar 的积测度上用 Cauchy，
\[
 E\int(p-k_t)(\log p-\log k_t)
 \le (E\|p-k_t\|_1)^{1/2}
          \left(E\int (p+k_t)|\log p-\log k_t|^2\right)^{1/2}
 \le C_A b^{-1/384}.
\]
左边是两向熵和。若 \(\rho=E p\)，则
\(E D(p\Vert k_t)=I(H;\mathcal O)+D(\rho\Vert k_t)\)。条件再混合用 Jensen 或数据处理，得 H3 的全部断言。
