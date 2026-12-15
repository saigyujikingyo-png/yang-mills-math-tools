# 真实中心荷的面积级小劈裂

本页给一个不需要物理形状表、也没有纯度输入的原格定理。它说明对十月允许的一些紧单群，若直接要求原转移中所有相对真空的正能量有一致正下端，这个目标会失败。对局域词支撑相的质量隙，结论不矛盾。

取连续同态 \(\varphi:G\to B\) 到一个有限阿贝尔群，并取有限 \(A\le Z(G)\)，使 \(\varphi|_A\) 单射。三空间周期 \(n_i\ge3\)，\(V_s=n_1n_2n_3\)，\(A_i=V_s/n_i\) 是相应横截面的格面积。固定 \(\chi=(\chi_i)\in\widehat{A^3}\) 非平凡。记
\[
 D_\chi=\min_{\chi_i\ne1} A_i,\quad
 \sigma=\min_{\varphi(v)\ne1}s(v)>0,\quad
 \omega(h)=\max_{v\in G}\,[s(vh)-s(v)] .
\]
设普通 Wilson 转移最大本征值为 \(\lambda\)，电角色 \(\chi\) 块的最大本征值为 \(\lambda_\chi\)。原时间一步的相对能量为 \(\varepsilon_\chi=-\log(\lambda_\chi/\lambda)\)。在 \(\beta\) 充分大、\(\log(2V_s)=o(\beta D_\chi)\) 的极限中，
\[
 \boxed{\quad
 \max_{\substack{i,\ h\in A\\\chi_i(h)\ne1}}
       \frac{1-\Re\chi_i(h)}4\,e^{-\beta\omega(h) A_i}
 \ \le\ \varepsilon_\chi\
 \le C\beta V_s^2
             \exp[-(\beta\sigma-C\log\beta)D_\chi] .
      \quad}                                                       \tag{55}
\]
左式不要求存在检测用 \(\varphi\)，对任意实际有限中心角色成立。右式用有限商检测到电扭曲时必有大面积昂贵的面。

## 1　左式由一次真实电缝给出

令 \(U_h\) 是在空间 \(i\) 末缝 \(A_i\) 根边上作中心平移的酉算子。磁面不变，时间电核中只改对应 \(A_i\) 个面。方向取逆不改变 \(\omega\)，因为 \(s(v^{-1})=s(v)\)。对每个固定的时间边配置比较，再积分时间边，得逐点核
\[
          T-\alpha T U_h\ge0,\qquad
          \alpha=e^{-\beta\omega(h)A_i}.
\]
取 \(\chi\) 块的一个本征函数 \(f\) 及本征值 \(\mu\)。对
\(\mu(1-\alpha\chi_i(h)) f\) 取逐点绝对值，用上面的非负核，再与普通严格正真空配对。后者在中心平移下不变，于是
\[
   \frac{\mu}{\lambda}\le
          \frac{1-\alpha}{|1-\alpha\chi_i(h)|}.
\]
对数下端为
\(\frac12\log(1+2\alpha(1-\Re\chi_i(h))/(1-\alpha)^2)\)。
由 \(\log(1+x)\ge x/(1+x)\) 得 (55) 左式。未把逐点核非负性当成算子半正定性。

## 2　指定方向的大面矩几乎不损失指数

设时间有 \(n\ge3\) 步。用纯电扭曲 \(h\in A^3\)，记 \(\mu_h\) 为 [SPARSE](SPARSE.md) 中除以普通配分的有限测度。对面集 \(S\)，方向 \(j\) 的所有入射面记作 \(S_j\)。[删面证明 (184)](../../2026-12-12/variance64/TWIST.md) 在最后做四次 Hölder **以前**给
\[
    \mu_h\exp\!\left(\beta\sum_{p\in S_j}s(U_p\tau_p)\right)
                     \le z_\beta^{-|S_j|}.
\]
所以对任意正数 \(\theta_j\) 总和为一，
\[
 \mu_h\{\varphi(U_p\tau_p)\ne1\ \forall p\in S\}
  \le \exp\!\left[-b_\beta\sum_{p=ij\in S}
                          (\theta_i+\theta_j)\right],\qquad
      b_\beta=\beta\sigma+\log z_\beta .
                                                                    \tag{56}
\]
取 \(z_\beta=\int e^{-\beta s(v)}dv\)。有 \(b_\beta\ge\beta\sigma-C\log\beta\)，常数只依赖固定群和表示。这一步把较重的份额给原时间方向，比四轴等权多保留一倍的主指数。

有限商面值是闭二上链 \(\varphi(\tau)+d\varphi(U)\)。把非零面按共三胞相邻分成连通分量，每一部分仍闭。若 \(\chi(h)\ne1\)，至少有一根 \(i\) 满足 \(\chi_i(h_i)\ne1\)，其 \(0i\) 周期非零。因此至少一个连通分量的该周期非零。在 \(A_i\) 张平移的坐标 \(0i\) 二环面上，它都至少含一张 \(0i\) 面，故该分量总大小 \(m\ge A_i\)，其中至少 \(A_i\) 张是时间面。

对每个候选 \(m\) 面分量，取 \(\theta_1=\theta_2=\theta_3=4/b_\beta,\ \theta_0=1-12/b_\beta\)。充分大 \(\beta\) 时这些权合法。于是 (56) 中的总费用至少
\((b_\beta-16)A_i+8m\)，因为时间面每张付 \(b_\beta-8\)，空间面每张付 8。一个面至多有 \(4\cdot5=20\) 个共三胞邻面。遍历生成树两遍给候选总数上端 \(6nV_s\,20^{2m}\)。因 \(400 e^{-8}<1\)，求和即得
\[
       \frac{Z_h(n)}{Z(n)}
            \le C n V_s \exp[-(b_\beta-16)D_\chi]
                     \qquad(\chi(h)\ne1).                         \tag{57}
\]
无需选定各空间横面的具体穿孔位置，且没有把整组扭曲单独归一。

## 3　把时间放到面积指数长

用 \(Z_\chi(n)=\operatorname{Tr}_{\chi} T^n\)，\(Z_{\bf1}\) 为电平凡块。按实际电傅里叶投影，
\[
  Z_{\bf1}(n)\ge |A|^{-3} Z(n),\qquad
 0\le Z_{\bf1}(n)-Z_\chi(n)
      = |A|^{-3}\sum_h(1-\Re\chi(h))Z_h(n).
\]
故当
\[
    n=\left\lfloor c_2 e^{(b_\beta-16)D_\chi}/V_s\right\rfloor
\]
且 \(c_2>0\) 充分小，(57) 给
\( Z_\chi(n)\ge(2|A|^3)^{-1} Z(n)\ge(2|A|^3)^{-1}\lambda^n\)。
这样的时间盒只用同一裸作用和正转移，不调用该长宽比的 RG 历史。未减体积项时 \(Z_\chi(3)\le Z(3)\le1\)，且 \(\lambda\ge e^{-12\beta V_s}\)，后者用常数试函数和六面价各不超过 2。因而
\[
   (n-3)\varepsilon_\chi
        \le\log(2|A|^3)-3\log\lambda
        \le\log(2|A|^3)+36\beta V_s .
\]
代回即 (55)。

## 4　耦合两因子的紧单群实例

令 \(H\) 是任意给定忠实酉矩阵实现的连通紧单群，\(G=H\times\mathbb Z_2\)。给 \(p\ge q\ge1\)，在原 Wilson 价中使用忠实表示
\[
       \rho(v,z)= v^{\oplus p}\oplus(zv)^{\oplus q},\qquad
       s(v,z)=1-\frac{p+qz}{p+q}\frac{\Re\operatorname{Tr}v}{\dim v}.
\]
这正是[十月矩阵群规范](../../2026-12-12/physical-rg83/INPUT.md)，其李代数仍非阿贝尔单，两个因子在同一个面价中耦合。取 \(A=\mathbb Z_2\) 和自然有限投影，
\[
                         \sigma=\omega(-1)=\frac{2q}{p+q}.
\]
于是对每个非平凡电角色，在任意固定正物理空间长宽比的裸细化上，
\[
 \boxed{\qquad
     \lim_{N\to\infty}
       \frac{-\log(a E_\chi^{\rm phys})}{\beta_N D_\chi}
                       = \frac{2q}{p+q},
        \qquad E_\chi^{\rm phys}=\varepsilon_\chi/a .
     \qquad}                                                       \tag{58}
\]
例如 \(p=2,q=1\) 时主系数 \(2/3\)。这里 \(\beta_N\to\infty,\ D_\chi\asymp a^{-2}\)，多项式因子和 \(O(\log\beta)\) 次项都不影响主系数。在同样的格距与表示上，任意固定正周期 \(Z_\chi/Z\to 1/8\)，见 (57)。完整的八重谱结论见 [FINITE](FINITE.md)。

(58) 给原有限格转移中严格正而超多项式趋零的七个带电底能。局域规范不变词不改变这些电荷，因此不能由这些低态推断任何指定支撑相无隙。反过来，把真相正隙的证明建立在原有限盒**全谱**有统一正隙或普通一次纯度必接近一的假设上，已在这一类真实紧单群遇到障碍。此处也未把有限商检测用到连通简单群的中心扭曲上。
