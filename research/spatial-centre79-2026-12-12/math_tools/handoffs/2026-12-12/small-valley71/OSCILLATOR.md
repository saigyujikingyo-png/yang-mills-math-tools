# 冻结一根李代数变量后的离散谐振子

设空间边长 \(L_1,L_2,L_3\)，\(L=\max_i L_i,\ V=\prod_i L_i\)，记 \(\kappa=(\beta V)^{-1/3}\)。\(G\) 为紧连通矩阵群，\(\mathfrak g\) 有 Ad 不变实内积，维数 \(d>0\)。本页需要且仅需要
\[
 \gamma=\inf_{|X|=1}\|\operatorname{ad}X\|_{\rm HS}>0.               \tag{1}
\]
这等价于李代数中心为零。特别地，非阿贝尔简单李代数符合。有限群中心不影响 (1)。用正 Casimir 的符号时，简单情形 \(\gamma^2\) 为伴随表示的 Casimir，因为
\(\|\operatorname{ad}X\|_{\rm HS}^2=\sum_b|[e_b,X]|^2\)，其对应自伴矩阵的各特征子空间都是理想。

置 \(x=(x_1,x_2,x_3)\in\mathfrak g^3\simeq\mathbb R^N,\ N=3d\)，测度为 Lebesgue，\(\Delta\le0\)。记
\[
 Q(x)=\tfrac12\sum_{i<j}|[x_i,x_j]|^2,\qquad H=-\Delta/2+Q.
\]
窗口 \(\Omega_\kappa\subset\{|x|\le r/\kappa\}\) 是可测集，\(r>0\) 固定，允许依赖 \(L\)。所有函数以零延拓到 \(\mathbb R^N\)。设 \(W_\kappa\) 是窗口内的磁势指数，等于题设的 \(V_\kappa\)，假设
\[
 W_\kappa\ge a\kappa Q,\qquad a>0.
\]
定义
\[
 M_\kappa=\mathbf1_{\Omega_\kappa} e^{-W_\kappa/2},\quad
 P_\kappa=e^{\kappa\Delta/2},\qquad A_\kappa=M_\kappa P_\kappa M_\kappa,
 \qquad D_\kappa(f)=\langle f,(I-A_\kappa)f\rangle .                \tag{2}
\]
热核为 \((2\pi\kappa)^{-N/2}\exp[-|x-y|^2/(2\kappa)]\)。只在一步的两个端点限窗，没有在步内另杀死出窗路径。

## 1　实际 Wilson 磁项的统一下端

若给定忠实酉表示 \(\rho\) 以及归一实迹内积，写 \(s(g)=1-\operatorname{ReTr}\rho(g)/\dim\rho\)，\(m=\sup_{|X|=1}\|d\rho(X)\|_{\rm op}\)。对常值链接的原磁项
\[
 W_\kappa(x)=\kappa^{-3}\sum_{i<j}
  s(e^{\kappa x_i}e^{\kappa x_j}e^{-\kappa x_i}e^{-\kappa x_j})
\]
有
\[
 \boxed{\quad
  (1-m^2\kappa^2|x|^2/3)\,\kappa Q(x)
             \ \le\ W_\kappa(x)\ \le\ \kappa Q(x).}                \tag{3}
\]
故 \(m r<\sqrt3\) 时可用 \(a=1-m^2r^2/3\)，且 \(W_\kappa/\kappa\to Q\) 在每个紧集上一致。这里 \(\kappa^{-3}=\beta V\)，空间面每个正方向组合计一次。

证明取 \(A=\kappa d\rho(x_i),B=\kappa d\rho(x_j), C=[A,B]\)，均反 Hermite。群交换子与单位矩阵之差的归一 Frobenius 范数等于 \(\|[e^A,e^B]\|_F\)。逐次用矩阵指数的积分公式得
\[
 [e^A,e^B]=\int_0^1\!\!\int_0^1
       e^{(1-u)A}e^{(1-v)B} C e^{vB}e^{uA}\,du\,dv .
\]
记被积矩阵为 \(Y\)。其范数恒为 \(\|C\|_F\)，对 \(u,v\) 的 Lipschitz 常数分别至多 \(2\|A\|_{\rm op}\|C\|_F,2\|B\|_{\rm op}\|C\|_F\)。对独立均匀 \(u,v\)，总方差至多两个条件方差的期望之和，由先条件再作 Jensen 即得。各条件方差至多相应 Lipschitz 常数平方乘 \(1/12\)，故
\[
 \|E Y\|_F^2=\|C\|_F^2-\operatorname{Var}(Y)
  \ge\{1-(\|A\|_{\rm op}^2+\|B\|_{\rm op}^2)/3\}\|C\|_F^2 .
\]
再用 \(s\) 为弦距平方的一半即得 (3)。这个下端对恰好对易和几乎对易的三元组都适用，没有除以可能很小的交换子。

## 2　精确一维范数

对于 \(\tau>0,\ \lambda\ge0\)，令
\[
 B_{\tau,\lambda}=e^{-\lambda q^2/4} e^{\tau\partial_q^2/2} e^{-\lambda q^2/4}.
\]
则
\[
                 \|B_{\tau,\lambda}\|=
                   \exp[-\operatorname{arsinh}(\sqrt{\tau\lambda}/2)] .   \tag{4}
\]
事实上置 \(\theta=2\operatorname{arsinh}(\sqrt{\tau\lambda}/2)\)，有 \(\cosh\theta=1+\tau\lambda/2\)。核为
\[
 (2\pi\tau)^{-1/2}
 \exp[-\{\cosh\theta(q^2+q'^2)-2qq'\}/(2\tau)] .
\]
对 \(w(q)=e^{-\sinh\theta\,q^2/(2\tau)}\) 作高斯积分得 \(B_{\tau,\lambda}w=e^{-\theta/2}w\)。用正对称核的加权 Schur 估计得上端，亦可直接用
\(2|f(q)f(q')|\le |f(q)|^2w(q')/w(q)+|f(q')|^2w(q)/w(q')\)。
若 \(\lambda>0\)，该向量在 \(L^2\) 中给出等号。若 \(\lambda=0\)，由 Fourier 乘子知范数为一，没有 \(L^2\) 常数本征向量。

## 3　把动能分给两个活动方向

用三维实指标旋转，把 \(x\) 视作从 \(\mathbb R^3\) 到 \(\mathfrak g\) 的线性映射。取均匀 \(u\in\mathbb S^2\)。固定 \(X=xu\)，其余两个正交方向为 \(Y,Z\)。\(P_{\tau,u}\) 表固定 \(X\) 后仅在 \(Y,Z\) 上的热步。由 \(E|\,\xi u|^2=|\xi|^2/3\) 和标量 Jensen，对频域逐点有
\[
 e^{-\kappa|\xi|^2/2}\le
 E_u e^{-3\kappa(|\xi|^2-|\xi u|^2)/4},\qquad
                P_\kappa\preceq E_u P_{3\kappa/2,u}.              \tag{5}
\]
用同一个 \(M_\kappa\) 夹住两侧。\(Q\) 为指标二形式范数平方的一半，在指标旋转下不变，故
\[
 W_\kappa\ge \tfrac12 a\kappa
                     (|\operatorname{ad}X\,Y|^2+|\operatorname{ad}X\,Z|^2).
\]
只用此下端，不要求窗口或 \(W_\kappa\) 在指标旋转下不变。把右端代入 (2) 的两个磁半权后，剩下的是两侧同一个模至多一的乘法。对每个固定 \(X\) 取算子范数，按 \(\operatorname{ad}X\) 的奇异值 \(s_j(X)\) 分解成两份真实的一维乘积。由 (4) 得
\[
 \langle f,A_\kappa f\rangle
 \le \int |f(x)|^2 E_u \exp\left[-2\sum_{j=1}^{d}
      \operatorname{arsinh}\!\left(\frac{\kappa\sqrt{3a/2}}{2}s_j(xu)\right)
                       \right]dx .                                 \tag{6}
\]
奇异值为零的方向只贡献一。这里没有把不能同时对角化的不同冻结方向的算子相乘。

## 4　全局离井代价

实反对称矩阵的正奇异值成对出现。对 \(v\ge0\)，\(z\mapsto\operatorname{arsinh}(v\sqrt z)\) 在正半轴递增、凹且在零点为零，故次可加。由 (1)，
\[
 \sum_j\operatorname{arsinh}(v s_j(X))
       \ge2\operatorname{arsinh}(v\gamma |X|/\sqrt2).
\]
定义
\[
 b=\frac{\sqrt{3a}\,\gamma}{4},\qquad
 d_b(z)=1-e^{-4\operatorname{arsinh}(bz)},\qquad
 \phi(z)=\int_0^1 d_b(zt)\,dt,\quad z\ge0.
\]
\(d_b\) 递增凹。将 \(x^*x\) 的三个特征值写成 \(|x|^2 w_i\)，\(w_i\ge0,\sum w_i=1\)。由凹性，
\[
 E_u d_b(\kappa|xu|)
 =E_u d_b\!\left(\kappa|x|\sqrt{\sum_i w_i u_i^2}\right)
 \ge\sum_i w_i E_u d_b(\kappa |x|\,|u_i|)
 =\phi(\kappa|x|).
\]
最后一步用单位球面上单坐标的绝对值在 \([0,1]\) 均匀。\(x=0\) 直接取零。故 (6) 给
\[
 \boxed{\quad D_\kappa(f)\ \ge\ \int\phi(\kappa|x|)|f|^2
            \ \ge\ c_r\kappa\int|x||f|^2,\qquad
        c_r=\phi(r)/r\ge d_b(r)/(2r)>0.\quad}                     \tag{7}
\]
最后一式用窗口和凹性。第一式即使不用窗口也成立，只要 \(W_\kappa\ge a\kappa Q\) 在所用支撑上成立。 \(\phi'(0)=\sqrt{3a}\,\gamma/2\)，\(\phi(\infty)=1\)。若需直接计算，置 \(v=\operatorname{arsinh}(bz)\)，对 \(z>0\)
\[
        \phi(z)=1-\frac{(1-e^{-3v})/3+(1-e^{-5v})/5}{2bz}.           \tag{8}
\]
因此在固定 \(L\) 时缩小 \(r\) 不会使离井常数退化。若原步为协方差 \(\kappa G\) 的平移不变高斯且 \(G\succeq \alpha I\)，由 Fourier 序先改成 \(\alpha\kappa I\) 得到同样的下端，此时在 \(b\) 中把 \(a\) 换为 \(\alpha a\)。
