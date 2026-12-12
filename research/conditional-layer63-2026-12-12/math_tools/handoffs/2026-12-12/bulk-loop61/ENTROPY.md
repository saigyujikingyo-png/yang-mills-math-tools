# 原 Wilson 凸分支的条件熵与真核的熵预算

本页先列出 [DIRICHLET](DIRICHLET.md) 直接可用的凸域估计，再给 [PULLBACK](PULLBACK.md) 真核的对应上端。令
\(\operatorname{Ent}_\mu f=E_\mu(f\log f)-(E_\mu f)\log(E_\mu f)\)
对非负函数定义，\(0\log0=0\)。下文的常数不依实维数。实值方差式可对复读数分量相加。

## 1　含角点的凸域

若 \(\mu\) 是有限维有界开凸域内 \(e^{-\Phi}\) 归一化的概率律，\(\Phi\) 在闭包上光滑且
\(\nabla^2\Phi\ge T_*>0\)，则
\[
 \operatorname{Ent}_\mu f\le
       \frac12 E_\mu\frac{\langle\nabla f,T_*^{-1}\nabla f\rangle}{f},
 \qquad
 \operatorname{Var}_\mu g\le
                     E_\mu\langle\nabla g,T_*^{-1}\nabla g\rangle .
                                                                    \tag{265}
\]
先取闭包上的光滑 \(f>0,g\)。这里 \(T_*\) 是固定矩阵。给出 [Bobkov 与 Ledoux 第 3 节](https://www.math.univ-toulouse.fr/~ledoux/BrunnMinkowski.pdf#page=6) 的 Prékopa–Leindler 方法在该域上的短证明，以免对切片角点额外设光滑条件。

线性换元使 \(T_*=I\)，写 \(h=\log f\)。对充分小的 \(t>0,\ z=(1-t)x+t y\)，强凸性与 \(h\) 的 Taylor 给
\[
 \begin{split}
 (1-t)(h(x)-\Phi(x))-t\Phi(y)
 &\le (1-t)h(z)-\Phi(z)
    +t(1-t)\left(\langle\nabla h(z),x-y\rangle
                                -\tfrac{1-Ct}{2}|x-y|^2\right)\\
 &\le (1-t)h(z)-\Phi(z)
               +\frac{t(1-t)}{2(1-Ct)}|\nabla h(z)|^2 .
 \end{split}
\]
将三个函数指数化并延零到凸域外。若
\(w((1-t)x+t y)\ge u(x)^{1-t}v(y)^t\)，则
\(\int w\ge(\int u)^{1-t}(\int v)^t\)。
对这里的正连续内点函数，可沿坐标归纳此积分式。单维时将两个输入归一，令 \(y=T(x)\) 按递增分位数配对，\(v(T(x))T'(x)=u(x)\)。对 \(w\) 作变量代换，用
\((1-t)+tT'\ge (T')^t\) 即得。高维先对末坐标的区间截面用单维式，再对边缘用归纳。各投影内点的截面边缘连续，由凸域的截面端点连续及有界收敛得到，零质量截面可略去。

因此
\[
 (1-t)\log E_\mu e^h
 \le \log E_\mu\exp\!\left((1-t)h+
                    \frac{t(1-t)}{2(1-Ct)}|\nabla h|^2\right).
\]
在 \(t=0\) 取右导数，得到熵式。代 \(f=1+\epsilon g\) 比较二次项得方差式。允许 \(f=0\) 时可先加正数再取极限。对乘积凸域直接取 \(T_*\) 的分块对角矩阵。

## 2　回到真实原边

对 [DIRICHLET (260)–(264)](DIRICHLET.md) 的凸分支设 \(\varepsilon_s<1\)，令 \(\mu_{\cal C}\) 为给定外部 \(\omega\) 后进一步限制于 \({\cal C}_\omega\) 的归一原律。内部规范不变的 \(g\) 以 \(A\) 读作 \(\widetilde g\)，则
\[
 \operatorname{Var}_{\mu_{\cal C}} g
  \le \frac{E_{\mu_{\cal C}}\langle\nabla_{\cal H}\widetilde g,
                      {\cal D}^{-1}\nabla_{\cal H}\widetilde g\rangle}
                 {(1-\varepsilon_s)\beta}
  \le \frac{E_{\mu_{\cal C}}\sum_{e\in I_D}|\nabla_e g|^2}
                       {(1-\varepsilon_s)\beta\lambda_s}.           \tag{266}
\]
熵式右侧将二次型或逐边平方和除以 \(2g\) 后置入期望。导数只要求在切片闭包及其小邻域内光滑。指数的左平凡化微分
\(X\mapsto\int_0^1\operatorname{Ad}_{e^{rA_e}}X\,dr\)
范数至多一，限制在 \({\cal H}\) 也不增大范数。实际原边和所取代表之间只差各边的固定等距旋转，故 (266) 的第二式没有角度修正。

令 \(G_\omega\subset{\cal C}_\omega\) 为任一可测事件，\(\mu_\omega\) 为完整的原条件律，则
\[
   \mu_\omega(G_\omega)\operatorname{Var}_{\mu_\omega|G_\omega}g
           \le \mu_\omega({\cal C}_\omega)\operatorname{Var}_{\mu_{\cal C}}g .
                                                                    \tag{267}
\]
熵也有同式。用方差或熵的条件分解即可，零质量项取零。这使 (266) 可用于由小规事件挑出的子集，无需宣称截断后的事件本身为凸集。对两份给定外边后独立抽的真条件副本，左端还支配
\(\tfrac12 E_\omega[\mathbf1_{G_\omega}(U)\mathbf1_{G_\omega}(U')
|g(U)-g(U')|^2]\)。

## 3　任意历史层的熵费用

采用 [PULLBACK](PULLBACK.md) 的真核，给定 \(U\) 后的条件律记为 \(K_U\)。令 \(F\ge0\) 为有界规范不变粗读数，\(B(U)=E_{K_U}F,\ D_{\rm ent}(U)=\operatorname{Ent}_{K_U}F\)。对可动集合 \(I\) 取 \(d_*\ge\|M P_I\|\)。则
\[
     \boxed{\quad
          \frac{\|P_I\nabla B(U)\|^2}{2B(U)}
                     \le d_*^2\kappa\, D_{\rm ent}(U) .
           \quad}                                                   \tag{268}
\]
在 \(B=0\) 处左端取零。证明先对一键噪声 \(n\) 考察
\(\phi(t)=-\kappa s_G(ne^{-t v})\)。酉性给 \(\phi''(t)\ge-\kappa|v|^2\)，且
\(\phi'(0)=\langle S,v\rangle,\ S=\kappa\Pi(n-I)\)。
从下方 Taylor 并用 Haar 右不变性，得每个实 \(t\) 上
\[
                 E\exp(t\langle S,v\rangle)
                              \le \exp(\kappa t^2|v|^2/2).
\]
给定全部标签后相乘，代 \(v_b=(Mu)_b\) 得
\[
     E_{K_U}\exp(t Z_u)\le
          \exp(\kappa t^2\|Mu\|_2^2/2),\qquad
                            Z_u=\sum_b\langle S_b,(Mu)_b\rangle .
\]
此处若读到标签，\(E_{K_U}\) 表示同一联合律下先取标签再取输出。非零系数在光滑确定分支，不依标签。按 [PULLBACK (232)](PULLBACK.md)，
\(D_u B=E_{K_U}[F Z_u]\)。
用概率密度 \(F/B\) 作 Jensen，
\[
       t D_u B/B\le D_{\rm ent}/B+\log E_{K_U}e^{t Z_u}.
\]
对 \(t\) 两号优化，取 \(u=P_Iu,\ \|u\|=1\) 得 (268)。\(B=0\) 时由真噪声密度处处正，\(F\) 在乘积 Haar 上几乎处处为零，可一并略去。

沿 [SOURCE (217)](SOURCE.md) 的同一真历史，如果 \(B_k\ge0\)，则
\[
 \begin{split}
  \sum_{j=k+1}^N E D_{{\rm ent},j}
       &= \operatorname{Ent} B_k-\operatorname{Ent} B_N,\\
 \sum_{j=k+1}^N \frac{L_j^2}{(1+\Delta_j)b_0\beta_{N,p}(j)}
                    E\frac{\|P_{I_j}\nabla B_j\|^2}{2 B_j}
       &\le \operatorname{Ent} B_k-\operatorname{Ent} B_N .
 \end{split}                                                       \tag{269}
\]
第一式为 \(x\log x\) 的条件期望望远镜，第二式用 (268) 与 [SHARP](SHARP.md)。这两式允许真实非 Wilson 中间边缘。用 (266) 接到某个历史层时，仍须另有该层相应的条件律控制。

## 4　一个分支内的相对收缩

若给定 \(\omega\) 时所有 \({\cal C}_\omega\) 的内部细边都可动，且统一有 \(\|M P_{I_D}\|\le d_*\)，令
\[
               \rho=\frac{b_0 d_*^2}{(1-\varepsilon_s)\lambda_s}.
\]
条件先抽 \(\mu_{\cal C}\) 再抽真 \(K_U\)，得到
\[
 \operatorname{Var}_{\mu_{\cal C}} B
     \le\rho E_{\mu_{\cal C}}\operatorname{Var}_{K_U} F,\qquad
 \operatorname{Ent}_{\mu_{\cal C}} B
     \le\rho E_{\mu_{\cal C}}\operatorname{Ent}_{K_U} F.              \tag{270}
\]
第二式取 \(F\ge0\)，第一式允许任意有界规范不变读数。将右边条件损耗写成该联合律下粗读数的总方差或总熵减左边，便有系数 \(\rho/(1+\rho)\)。这对给定分支成立，不用真实原条件律恰被该分支占满。
