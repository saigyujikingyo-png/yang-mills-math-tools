# 多重整数平台的平方根损失确实可达到

本例检验 [CROWD (C3)](CROWD.md) 中只经热压的指数下端。它也解释 [RIGID (R3)](RIGID.md) 为何要直接读原方体的外幂或动量。下面的形状表对四轴对称，每个方向有离散正谱、整数重数，每个有限盒首根单重，并服从 [UV (U1)](../physical-axis84/UV.md) 的联合短时型上端。它有整数平台 \(k=8\)，首个超出平台的激发阈值为 \(m=2\mu\)，但无限空间热压的指数恰是 \(\mu\)。这是形状模型，未将其标成十月 Wilson 场。

## 1　四个方向的共同配分

取 \(\mu>0\)。对 \(a\in\{0,1\}\) 记
\[
 \theta_l^a(s)=l^{-1}\sum_{n\in\mathbb Z}
     e^{-s[2\pi(n+a/2)/l]^2},\qquad
       \theta_\infty(s)=(4\pi s)^{-1/2}.
\]
对正周期 \(\mathbf l\) 及 \(\alpha\in\{0,1\}^4\)，令
\[
  \log Z_\alpha(\mathbf l)=\frac{\prod_i l_i}{2}
    \int_0^\infty e^{-\mu^2s}
       \left[\prod_i\theta_{l_i}^{\alpha_i}(s)-\theta_\infty(s)^4\right]
                                  \frac{ds}{s},\qquad
  Z(\mathbf l)=\tfrac12\sum_{\alpha\in\{0,1\}^4} Z_\alpha(\mathbf l). \tag{P1}
\]
高斯的 Fourier 展开给
\(\theta_l^a=\theta_\infty\sum_{n\in\mathbb Z}(-1)^{an}e^{-n^2l^2/(4s)}\)。因此零端绝对收敛，大端由质量项控制。每个非零绕数距离 \(d=\|\mathbf n\mathbf l\|\) 的贡献含
\[
       \int_0^\infty s^{-3}
                 e^{-\mu^2s-d^2/(4s)}\,ds
             \ \le\ C d^{-4}e^{-\mu d/2}.
\]
此式由取一半指数用算术几何均值，另一半只留高斯得到。故在任意固定正紧比例上一致有
\[
               Z(T\mathbf l)=8+O(e^{-cT}).
\]
此外 \(|\log Z_\alpha|/\prod l_i\) 在最短周期趋无穷时趋零，\(p(\infty^4)=0\)。

## 2　任一轴作时间即投影到偶数粒子

写 \(\mathbf l=(t,\mathbf L)\)，\(V=\prod_i L_i\)，\(\alpha=(a,\tau)\)。记
\[
 \begin{split}
 E_{\mathbf n,\tau}
 &=\sqrt{\mu^2+\sum_{i=1}^3[2\pi(n_i+\tau_i/2)/L_i]^2},\\
 B_\tau(\mathbf L)
 &=\frac V2\int_0^\infty e^{-\mu^2s}\theta_\infty(s)
     \left[\prod_{i=1}^3\theta_{L_i}^{\tau_i}(s)-\theta_\infty(s)^3\right]
                                                \frac{ds}{s}.
 \end{split}
\]
把 (P1) 中时间的零绕数分出，其余项在空间上用动量和。对 \(p>0\) 使用
\[
 \int_0^\infty s^{-3/2}e^{-E^2s-p^2t^2/(4s)}\,ds
                            =\frac{2\sqrt\pi}{pt}e^{-ptE}
\]
即得
\[
 Z_{a,\tau}=e^{t B_\tau}
       \prod_{\mathbf n\in\mathbb Z^3}
                  (1-(-1)^a e^{-tE_{\mathbf n,\tau}})^{-1}.
\]
合并两个时间符号，
\[
 Z(t,\mathbf L)=\sum_{\tau\in\{0,1\}^3} e^{t B_\tau}
   \sum_{\substack{m_{\mathbf n}\in\mathbb Z_{\ge0}\\
                    \sum_{\mathbf n}m_{\mathbf n}\ {\rm even}}}
                e^{-t\sum_{\mathbf n} m_{\mathbf n}E_{\mathbf n,\tau}}.
                                                                    \tag{P2}
\]
只取有限支撑的占据数。每个谱编号系数为一，恰由 (P1) 的 \(1/2\) 实现。全部重数有限，任一正时间的迹有限。绕数展开中
\(B_0-B_\tau>0\) 对 \(\tau\ne0\) 成立，因为差项的系数 \(1-(-1)^{\mathbf n\cdot\tau}\) 非负，且至少一项严格正。故每个有限盒首指数为 \(B_0>0\)，首根单重。逐轴正热迹给出压强非增性。

在大盒，八个空占据态的能量 \(B_0-B_\tau\) 均指数小，其余能量至少 \(2\mu\)。零扭曲扇区中两个零动量量子的能量恰是 \(2\mu\)，所以 \(E_9(T,T,T)=2\mu\) 对大 \(T\) 成立。每个固定 \(j\ge9\) 都可用固定有限个动量模式的双占据态上控，故 \(E_j(T\mathbf l)\to2\mu\)。这种首根单重不能用来把平台整数改成 1。

## 3　热压与紫外界

由 (P2)，在真空归一后设
\(L_\tau(t)=\sum_{\mathbf n}-\log(1-e^{-tE_{\mathbf n,\tau}})\)，则
\[
         L_0(t)-\log2\le S_{\mathbf L}(t)
                         \le \log8+\max_\tau L_\tau(t).           \tag{P3}
\]
下界来自只留 \(\tau=0\) 时两种时间符号中的第一项。固定 \(t>0\) 送三根空间轴到无限，八个和除以体积有同一积分极限。所以
\[
 e_p(t)=\int_{\mathbb R^3}
   -\log(1-e^{-t\sqrt{\mu^2+|\mathbf p|^2}})
                      \frac{d^3\mathbf p}{(2\pi)^3},\qquad
          \lim_{t\to\infty}-t^{-1}\log e_p(t)=\mu .
\]
下端可积在任一小动量球上，上端将指数提出 \(e^{-(t-1)\mu}\) 后用时长一的可积函数控制。于是 \(m/2\) 的压强指数达到。

对 \(0<s\le1,\ L_i\ge s,\ t\ge s/2\)，有
\[
 L_\tau(t)\le\sum_{r\ge1}\frac{e^{-\mu rs/4}}r
                           \prod_i(1+C L_i/(rs))
       \le C_\mu V s^{-3}(1+\log(1/s)).
\]
第一步用 \(E\ge\mu/2+c\sum_i|n_i+\tau_i/2|/L_i\) 及一维几何和。现在 \(Vs^{-3}\ge1\)，故对 \(t\ge s\) 有
\(H(t)\le2S(t/2)\le C_\mu V s^{-3}(1+\log(1/s))\)。
沿周期伸长积分 \(-\partial_t p=H/(t^2V)\)，即得相同联合短时型的压强界。因而额外加入这项短时控制也不能单凭 \(m\) 把 (C3) 的一般系数从 \(1/2\) 提到更大。

这里用的是投影后所有扇区的普通谱。每一未投影的时间符号并无单独正谱要求。例子也没有提供任意指定支撑相的上界，故与 (R3) 无冲突。
