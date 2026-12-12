# 由原核到中心角色的次指数下界

取 [PIN](PIN.md) 的 \(SU(2)\) 基本表示，\(4\le L_i\le L=\max L_i=h^{-o(1)}\)，\(V=L_1 L_2 L_3\)，\(h=\beta^{-1/2}\)，\(\kappa=h^{2/3}V^{-1/3}\)。按 [原转移 (1002)–(1003)](../small-flat71/TRANSFER.md)，写
\[
 B_h(X,Y)=z_\beta^{-3V}\exp[-(|X-Y|^2+S(X)+S(Y))/(2h^2)],
 \qquad T_h=P B_h P,\qquad \Lambda=e^{-F_0}.
\]
\(P\) 为全站点规变平均，\(S\) 为每张空间面计一次的 Wilson 磁作用，以单位虚四元数长一。记真空为 \(\lambda_0,\psi>0\)，\(\|\psi\|_2=1\)。记 \(\mathcal Z=\{1,-1\}^3\)，\(\xi_i\) 为只在 \(i\) 方向取负的元。令 \(\lambda_\chi\) 为非平凡中心特征标 \(\chi\) 所在物理空间内的真实首值。令 \(E_0\) 为
\[
 H=-\tfrac12\Delta_{\mathfrak{su}(2)^3}
       +\tfrac12\sum_{i<j}|[x_i,x_j]|^2
\]
的基态能量。在单位叉积的记法下这是 \(2^{2/3}e_0\)，因为四元数交换子是两倍叉积。用 (P1) 全轴的 \(S_i,T_i\)，则
\[
 \boxed{\displaystyle
 -h\log(1-\lambda_\chi/\lambda_0)
   \le \min_{i:\chi(\xi_i)=-1}\big(S_i-\kappa E_0 T_i\big)
                       +O_*(h^{7/10}).}                             \tag{S1}
\]
这里 \(O_*\) 只允许乘 \(L,1+|\log h|\) 的固定多项式，因而余项是 \(o(h^{2/3})\)，也是 \(o(\kappa T_i)\)。后一点用 (P1) 的 \(T_i\) 有逆多项式下界。取任何达到最小主作用的方向都可用，无需先裁决不同方向的近简并。

## 1　端点与物理平均

按 [ROOTS (1019)](../small-flat71/ROOTS.md)，\(U^\eta\) 为三轴中心缝，\(d_\eta\) 为全站点规变下逐边取 \(L_j\) 倍弦距的最大值的最小值。取固定充分大的 \(M\)，置
\[
 \rho=M L^4 h^{2/3},\qquad
 \mathcal H_\eta=\{X:d_\eta(X)\le\rho,\ S(X)\le M V h^2\}.
\]
在 \(\mathcal H_\eta\times\mathcal H_{\xi_i\eta}\) 上先同时乘掉 \(\eta\) 的中心缝。分别规变两端使它们接近 \(\Gamma(0),\Gamma(1)\)，后者与 \(U^{\xi_i}\) 规等价。以左指数写成 \(\exp(p)\Gamma(s)\)，\(s=0,1\)。从 \(d_\eta\) 的定义和小指数图的双 Lipschitz 界，
\[
 |p|\le C \rho\sqrt V/\min L_i\lesssim h^{2/3},\qquad
 |C_s p|\le \sqrt{2S}+C_*|p|^2\lesssim h .
\]
这里 \(C_s\) 为 (P4) 的面微分，\(C_*\) 仅有多项式费用。两个端点的最小正奇异值均至少 \(c/L\)，因它们和普通格旋度只差正交规变。故 \(p=c+v\)，其中 \(c\in\ker C_s,\ |c|\lesssim h^{2/3},\ |v|\lesssim h\)。无需去掉 \(c\) 中的规方向。

在每个选定规变的逐站半径 \(h\) 邻域内，\(p\) 只多变动 \(O(h\sqrt V)\)，仍满足同一端点界。真实的 \(T_h^n=P B_h^n P\) 恰允许两端独立 Haar 平均。上述邻域乘积的负对数乘 \(h\) 至多 \(C hV(1+|\log h|)\)。中心缝的同时作用保持 \(B_h\)。由 [KERNEL (K1)](KERNEL.md) 的整段形式，在
\(n=2\lceil h^{-1/2}\rceil+\lceil T_i/h\rceil\) 有
\[
 T_h^n(X,Y)\ge
      \Lambda^n\exp[-(S_i+C_*h^{7/10})/h] ,
   \qquad (X,Y)\in\mathcal H_\eta\times\mathcal H_{\xi_i\eta}.         \tag{S2}
\]

## 2　真空项与谱差

由 [REDUCE (12)](../spatial-shape72/REDUCE.md) 取 \(N=1\)，对真空和每一角色的首值有
\[
 -\log(\lambda/\Lambda)=\kappa E_0+O_*(\kappa^2),\qquad
 h\log(\Lambda^n/\lambda_0^n)=\kappa E_0 T_i+O_*(h^{7/6}).             \tag{S3}
\]
第二式用 \(nh=T_i+O(h^{1/2})\)。这是对真空的共同一次系数的使用。直接把两个 (S3) 相减无法估到指数小的角色差。

取 \(\lambda_\chi\) 的归一本征函数 \(f\)。对 \(g=f,\psi\)，由 (S3) 有 \(\lambda(g)/\Lambda\ge1-C h^{2/3}\)，\(\lambda(g)\ge e^{-CV}\)。结合 [GAP (1032)](../small-flat71/GAP.md) 即有
\[
 \int D_1(X)|g(X)|^2\,dX\le C L^4 h^{2/3},
 \qquad
 \|1_{\{S>MVh^2\}}g\|_2\le e^{CV-MV/2},
 \qquad D_1=\min(1,\min_\eta d_\eta).
\]
第二界来自电卷积收缩和外端磁半权，\(P\) 与磁乘子对易。故选 \(M\) 足够大，两波在 \(\bigcup_\eta\mathcal H_\eta\) 的平方质量各至少 \(7/8\)。这些集合由 (1019) 两两不交且中心平移等分两波的平方质量。

正本征式还给 \(\|\psi\|_\infty\le z_\beta^{-3V}/\lambda_0\le e^{CV(1+|\log h|)}\)。在 (S2) 的同一集合内由 (S3)
\[
 \frac{T_h^n(X,Y)}{\lambda_0^n\psi(X)\psi(Y)}
    \ge\exp[-(S_i-\kappa E_0 T_i+C_*h^{7/10})/h].                     \tag{S4}
\]
令 \(d\mu=\psi^2dX,\ u=f/\psi\)，选 \(\chi(\xi_i)=-1\)。按 [真空变换 (1045)](../small-flat71/CENTRE.md)，
\[
 \begin{split}
 n(1-\lambda_\chi/\lambda_0)
 &\ge 1-(\lambda_\chi/\lambda_0)^n\\
 &=\tfrac12\iint |u(X)-u(Y)|^2
    \frac{T_h^n(X,Y)}{\lambda_0^n\psi(X)\psi(Y)}\,d\mu(X)d\mu(Y)\\
 &\ge \tfrac12 \exp[-(S_i-\kappa E_0 T_i+C_*h^{7/10})/h]
       \iint_{\mathcal H_1^2}|u(X)+u(Y)|^2\,d\mu(X)d\mu(Y).
 \end{split}
\]
最后一步只留 \(\mathcal H_1\times\mathcal H_{\xi_i}\)，再平移第二个变量。末积分恰为
\(2\mu(\mathcal H_1)\int_{\mathcal H_1}|f|^2\,dX+2|\int_{\mathcal H_1}u\,d\mu|^2\)，有统一正下界。吸收 \(O(h\log(2n))\) 并对方向取最小即得 (S1)。

(S1) 也给 \(-h\log[-\log(\lambda_\chi/\lambda_0)]\) 同样的上界。这里给出的方向是实际中心分裂量的下界。系数若要认定为等式仍需反向界，且这里没有将中心通量分裂认作中性局域谱隙。

