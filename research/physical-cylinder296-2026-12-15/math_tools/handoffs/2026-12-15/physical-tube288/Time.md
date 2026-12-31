# 将总热时间的差留到最后处理

这一加强只需 [Joint A4](Joint.md) 中一格宽矩形的证法、[Rows R1–7](Rows.md) 和 [Conjugate S5–13](Conjugate.md)。保持原截断 \(n\asymp b^{1/12}\)。有
\[
     E\mathcal J(p_e,k_{z_e})
       \le C_A\big(n^{-1}+s^{-2}E|m_e-z_e|^2\big).                \tag{D*}
\]
结合 [Sharp B8](Sharp.md) 与 [Reset C1](Reset.md)，每边上端成为
\[
             C_A\big(b^{-1/12}+s^2 b^{-1/24}+\tau^2/s^2\big).
\]
其中 \(s^2=b/\beta\)，开放盒 \(\tau=0\)，周期格 \(\tau=1/M\)。宽、窄矩形的 S1 双向熵都可取 \(C_A b^{-1/12}\)。

## 1　树规的窄条与系数误差

R1 中每个树规键是至多三只单位宽、长 \(O(n)\) 矩形的共轭积。用 A4 的一步正性和无偏延拓有
\[
              \|\,|h-I|\,\|_q\le C_q\sqrt{n/\beta}.
\]
这里只用固定阶。简述 A4 的独立性要求。令 \(F\) 是短条长边路径积的一个实坐标，\(f\) 是 T3 逐键无偏延拓，\(Z=X+Y+\xi/\sqrt\beta\)，\(G_X=F(X)-f(Z-X)\)，\(G_Y=F(Y)-f(Z-Y)\)。对 \(\sinh(uG_X)\) 的同侧 Gram 取真实正余弧有 \(E\sinh(uG_X)\sinh(uG_Y)\ge0\)。故
\[
 E\cosh(2u(F(X)-F(Y)))\le E\cosh(u(G_X-G_Y))
 \le E\cosh(u(G_X+G_Y))\le e^{C u^2 n/\beta}.
\]
第一步用条件 Jensen，末步给两层后和式中心化，对标准高斯的 Lipschitz 常数为 \(O(\sqrt{n/\beta})\)。此步只需长 \(O(n)\) 路无重边，\(n\ll\beta\) 及局部提升，完全不使用 Joint 的联合极限。

R2 的余项因而为 \(O_{L^q}(n/\beta)\)，乘一个中心化对数后为 \(O_{L^q}(n^{3/2}\beta^{-3/2})\)。用 \(G_D\) 行和上端 \(Cn^2\) 得 R3 余项 \(O_{L^q}(n^{7/2}\beta^{-3/2})\)。R4–5 在 \(j\le\sqrt\beta\) 时相应为 \(O_{L^1}(j^3 n^{7/2}\beta^{-3/2})\)。截断例外及三阶 Taylor 余项用三阶矩 \(O((n/\beta)^{3/2})\) 已足。累加 \(O(b)\) 步的系数为
\[
       j^3 b n^{7/2}\beta^{-3/2}\le C(js)^3 n^{-5/2}.
\]
此时在 S6–7 **保持**实际 Dirichlet 总时间 \(t_D\)。置 \(q_D(h)=E_*k_{t_D}(M^{-1}h)\)，单管先左乘 \(z_e^{-1}\)，故 \(M=z_e^{-1}m_e\)。宽、窄矩形的 \(M\) 取 S3–4 的原值。保留其余步收缩及高频尾，反演给
\[
 E\alpha_D:=E[s^3\|p-q_D\|_\infty]\le C_A n^{-5/2},\qquad
 E\left|\int v(p-q_D)\right|\le C_A n^{-5/2}.
\]
后式用基本表示 \(j=1\) 且 \(s\le\sqrt A\)，\(v=1+|1-h|^2/s^2\)。不将 \(O(s^2/n)\) 的时间误差混入 \(\alpha_D\)。

## 2　用共同的小热增量比较两个时间

取 \(t\) 为目标热时间，\(k=k_t\)，则 \(c s^2\le t,t_D\le C s^2\)，\(|t-t_D|\le C s^2/n\)。无论哪一个时间更长，把较长热核表示成较短热核左乘独立 \(Z\sim k_{|t-t_D|}\) 的混合。若时间相同，取 \(Z=1\)。基本字符及角弦比较给 \(E_Z\theta(Z)^2\le C s^2/n\)。

更具体地，令 \(u=\min(t,t_D)\)。若 \(t_D\ge t\)，取 \(A=MZ, B=1\)，否则取 \(A=M,B=Z\)。则两份比较密度分别是 \(k_u(A^{-1}h)\) 与 \(k_u(B^{-1}h)\) 的混合。\(T(x,y)=(x-y)^2/(x+y)\) 由 Cauchy 联合凸，对两份同时混合。变量替换 \(h=B x\)，用 \(v(Bx)\le2v(x)+2|1-B|^2/s^2\)、\(\int T\le2\)，并对相同的 \(u\) 调用 S11 的单中心比较，得
\[
 \int v T(q_D,k)\le C_A E_*E_Z\frac{\theta(B^{-1}A)^2+\theta(B)^2}{s^2}
        \le C_A(\gamma+1/n),\qquad \gamma=E_*\theta(M)^2/s^2 .
\]
S11 中指数常数只依赖 \(u/s^2\) 的正下端。另一方面
\[
 \int v(q_D-k)=
     \frac{e^{-3t_D/2}E_*|1-M|^2+2(e^{-3t/2}-e^{-3t_D/2})}{s^2}
         \in[-C_A/n,\gamma+C_A/n].
\]
故 S8 的 \(E|J|\le E\gamma+C_A/n\)。S13 首步的非负性改为支付 \(C_A/n\)，随后的 \(q_D>2k\) 部分改用上面的联合凸估计，所有其余行照旧。由 S9–10 得平均双向熵
\[
           \le C_A(E\gamma+n^{-1}+\sqrt{E\alpha_D})
           \le C_A(E\gamma+n^{-1}).
\]
这给 D*。矩形时由 C1 及 R9，有 \(E\gamma\le C_A/n\)。无需 S1 中把 \(t_D\) 预先换成 \(t\) 的频率误差。
