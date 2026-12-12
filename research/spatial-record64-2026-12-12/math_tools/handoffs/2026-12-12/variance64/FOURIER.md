# 原整谱的电荷分解，只用一条正的商群带链

用 [TRANSFER (231)–(238)](TRANSFER.md) 的**同一**普通周期正核。现在把切口的三个中心字母精确求和。其平凡特征标给只含商群带的严格正核，其余每个特征标只需在这同一个正链上乘模至多一的逐段函数。真原谱分解给不含稀有扇区分母的非负费用。若只要逐相判据，另有 [NEUTRAL (245)](NEUTRAL.md) 的较小半径方法。

设 \(H=A^3,\ B=|H|\)。三维空间内取同一组缝，按 [TWIST (183)](TWIST.md) 的符号令平坦中心平移 \(h\in H\) 作用于切口。这里 \(h\) 为群元，曲率总取格步一。\(m\) 仍为时间段数，\(V\) 为空间格点数。所有量在同一空间和同一裸耦合上比较。

## 1　有时间扭曲的末段仍使用相同的核

取 [CHAIN 第 1 节](CHAIN.md) 在所有情形都平移等变的绝对位。对每个商群薄带 \(q\)，片中心坐标 \(w\) 加一条代表 \(h\) 的平坦中心一上链，记作 \(w+h\)，则 \(b(q,w+h)=b(q,w)+h\)。恢复律 \(R_{q,b+h}\) 是 \(R_{q,b}\) 的相应平移，因为 (213) 解集或备用的 \(\mathcal W_y\) 对应双射。在整个时间段的每一张空间片同时作此平移，电面和磁面均不变，商群坐标亦不变。故
\[
   a_d((q,b),(q',b'))=a_d((q,0),(q',b'-b))
                      =:c_d(q,q';b'-b).                            \tag{247}
\]
这一步对数平均及两份离散熵均保持不变。

取 \(e\in H\)，记 \(Z_e=Z_{0,e}\)。只改最后一条段，把终端的 \(b_0\) 改为 \(b_0+e\)，以此计算 (233) 记作 \(\widehat Z_e\)。按 (183) 的电面方向，完整原核对应将末段的终片 \(w_0\) 改为 \(w_0+e\)。确实可把电扭曲放在末段两带之间未读的一步，甚至当 \(d=2r+3\) 也有这样的位置。对它后面的全部空间片直到末段终片作同一平移，电扭曲即被吸收入终片。所有带的商群坐标保持，标记 \(b_0\) 在真实读数时仍取未平移的原片值。

用 (234) 的 \(\mathcal E,\ \varepsilon_1\) 和同一尺寸条件，有
\[
          0\le Z_e-\widehat Z_e\le m\mathcal E Z_0
                                        \qquad(e\in H).             \tag{248}
\]
这里 \(Z_0\) 为完整原周期，该式对罕见扭曲也有效。

**证明。** 置 \(p_e=Z_e/Z_0\in(0,1]\)。扭曲缝在所有薄带外，(214) 的小分支交换证明在各片沿用 \(L=0\) 的紧支撑版本。交换时只改相应带中真实边，附近无扭曲面，且带外闭面保持，因而权比原样成立。以 (184) 替换 (168)，得到真实条件总变差平均乘 \(p_e\) 后至多为单片 \(\varepsilon_1\)、双片 \(2\varepsilon_1\)。该结论保留所有切口的商群边和绝对位。反向 KL 的 (235) 仍适用，最后一段的对数振幅不变。若实际单片总变差均值为 \(v\)，凹性给
\[
               p_e H_2(v)\le H_2(p_e v)\le H_2(\varepsilon_1).
\]
其余费用线性。因此 \(p_e\log(Z_e/\widehat Z_e)\le m\mathcal E\)，用 \(1-e^{-x}\le x\) 即得 (248)。从未假设稀有扭曲的对数误差自身很小。

## 2　有限个商群链上的乘积均值

选字符的共轭约定使
\[
  z_\chi(n)=B^{-1}\sum_e\overline{\chi(e)}Z_e(n)
               =\operatorname{Tr}(P_\chi T_0^n)\ge0
        \qquad(\chi\in\widehat H).
\]
\(P_\chi\) 为 \(U_e\) 同时本征值 \(\chi(e)\) 的投影。记平凡特征标为 \(\mathbf1\)，有 \(z_{\mathbf1}=Z_{\rm el}\) 及 \(\sum_\chi z_\chi=Z_0\)。下文在每种周期用自身固定的分割。定义
\[
 \begin{split}
  C_d(q,q')&=\sum_{h\in H}c_d(q,q';h)>0,\\
  r_{\chi,d}(q,q')&=\frac{\sum_h\overline{\chi(h)}c_d(q,q';h)}
                                  {C_d(q,q')},\qquad |r_{\chi,d}|\le1,\\
  \widehat z_\chi&=B^{-1}\sum_e\overline{\chi(e)}\widehat Z_e
     =\int\prod_i C_{d_i}(q_i,q_{i+1})
                         r_{\chi,d_i}(q_i,q_{i+1})\,\prod_i dq_i .
 \end{split}                                                       \tag{249}
\]
确实，依次写 \(h_i=b_{i+1}-b_i\)，最后一项加 \(e\)，则 \(\sum_i h_i=e\)。每个这样的增量串总有 \(B\) 个起始位。傅里叶求和正好消去这个因子。\(C_d\) 为严格正核，和 (245) 的构造可以不同。其循环积分给 \(\widehat z_{\mathbf1}\)。令 \(\widehat E_n\) 表示按这些 \(C_d\) 核相乘归一的商群薄带律，则
\[
 \begin{split}
   \widehat R_{\chi,n}
      &:=\Re\,\widehat E_n\prod_i r_{\chi,d_i}(q_i,q_{i+1})
                          =\Re\,\widehat z_\chi/\widehat z_{\mathbf1},\\
       R_{\chi,n}&:=z_\chi/z_{\mathbf1}\ \in[0,1],\\
   |R_{\chi,n}-\widehat R_{\chi,n}|&\le 2B m\mathcal E,\qquad
   0\le z_{\mathbf1}-\widehat z_{\mathbf1}\le Bm\mathcal E\,z_{\mathbf1}.
 \end{split}                                                       \tag{250}
\]
由 \(Z_e\ge0\) 得 \(z_\chi\le z_{\mathbf1}\)。由 (248) 得每个 \(|z_\chi-\widehat z_\chi|\le m\mathcal E Z_0\)。再用 \(Z_0\le B z_{\mathbf1}\) 和 \(|\widehat R_{\chi,n}|\le1\)，即得比值误差。若无另外的反射条件，\(\widehat z_\chi\) 未必实或非负，取实部只是逼近真值。对不同周期不能共用未经变权的 \(\widehat E_n\)。

## 3　每种电荷有自己的非负费用

在同一中心 \(n\) 取三个整步 \(n-1,n,n+1\)，用上标 \(-,0,+\) 标记。令
\[
 u=\frac{Z_0^0}{\sqrt{Z_0^-Z_0^+}}=e^{-J_0/2},\qquad
 v=\frac{z_{\mathbf1}^0}{\sqrt{z_{\mathbf1}^-z_{\mathbf1}^+}},\qquad
 G_\chi=\frac{R_\chi^-+R_\chi^+}{2}-vR_\chi^0.
\]
有
\[
 \boxed{\begin{aligned}
              G_\chi\ge0,\qquad G_{\mathbf1}=1-v,\\
          1-u\le \sum_\chi G_\chi\le B^2(1-u).
 \end{aligned}}                                                   \tag{251}
\]
因 \(z_\chi\) 是同一非负谱和，\(G_\chi\) 恰为该电荷上两个谱向量之差的平方的一半，向量第 \(i\) 项分别是 \(e^{-(n\pm1)E_i/2}/\sqrt{z_{\mathbf1}^{\pm}}\)。这里 \(E_i\) 为格步能量。特别即使某电荷没有正谱也无须用它本身作分母。

为证第二行，改用完整谱的单位向量 \(P,Q\)，分母分别是 \(\sqrt{Z_0^-},\sqrt{Z_0^+}\)，内积为 \(u\)。令 \(a,b\) 为二者在中性部分的范数，均在 \([B^{-1/2},1]\)。有
\[
  \sum_\chi G_\chi
     =\tfrac12\|P/a-Q/b\|^2
     =\frac{1-u}{ab}+\frac{(a-b)^2}{2a^2 b^2}.
\]
取 \(a=\sin\alpha,\ b=\sin\gamma,\ 0\le\alpha,\gamma\le\pi/2\)，由两部分各用 Cauchy 得 \(u\le\cos(\alpha-\gamma)\)。故 \((a-b)^2\le2(1-1/B)(1-u)\)，代入得 (251)。这给出与完整热谱角等价的归一，所有电荷都只需同一个中性分母。

用 (250) 的 \(\widehat R\) 和
\[
   \widehat v=\min\left(1,\frac{\widehat z_{\mathbf1}^0}
                          {\sqrt{\widehat z_{\mathbf1}^-\widehat z_{\mathbf1}^+}}\right),
       \quad \widehat G_\chi=\left[\tfrac12(\widehat R_\chi^-+
                         \widehat R_\chi^+)-\widehat v\widehat R_\chi^0\right]_+ .
\]
设 \(\eta=B\max_{\pm,0}(m\mathcal E)<1\)，每周期用自身的 \(m\)。由 \(v\le1\) 及 (250) 单向夹逼，\(|\widehat v-v|\le\eta/(1-\eta)\)，故
\[
     |G_\chi-\widehat G_\chi|\le4\eta+\frac{\eta}{1-\eta},\qquad
        J_0\le -2\log\!\left[1-\sum_\chi\widehat G_\chi
                            -B\left(4\eta+\frac{\eta}{1-\eta}\right)\right]
                                                                    \tag{252}
\]
在方括号为正时成立。若 \(\widehat G_\chi\) 不取正部，第一式和最后的上端也同样成立。这里的同一 \(\eta\) 已吸收稀有扭曲的归一费用，无需对中心位误差开根。

取 \(n=L-1,\ L=R/a\)。沿 (237) 取 \(p=2\)，故 \(\eta=o_R(a^2)\)。于是对所有 \(\widehat G_\chi=O_R(a^2)\) 的细化子列，
\[
             \frac{J_0}{a^2}
                    \le \frac{2}{a^2}\sum_\chi\widehat G_\chi+o_R(1).
                                                                    \tag{253}
\]
反向由 (251)–(252) 给 \(2\sum_\chi\widehat G_\chi\le B^2 J_0+o_R(a^2)\)。因此这条正链上的判据既保留完整谱的指数，也保留相邻曲率的格距幂次。对 \(SU(2)\)，除中性谱压力外只有七个实乘积差。三个周期可用 (236) 的短段递推，每个短段都从同一作用、同一薄带规则给出。读数 \(\widehat R_{\chi,n}\) 在三个周期中**相同的常量部分**只乘 \(1-\widehat v\)，无需证明它本身趋零。

## 4　有条件可用的逐步衰减

给定某一 \(\chi\)，实部取绝对值后，
\[
   |\widehat R_{\chi,n}|
     \le\widehat E_n \exp\!\left(
          -\sum_i [1-|r_{\chi,d_i}(q_i,q_{i+1})|]\right).         \tag{254}
\]
若有充分的条件随机性使这一项为 \(o_R(a^2)\)，该电荷在 (253) 即可删去。每段可由有限中心增量分布 \(c_d/C_d\) 的一个特征标均值检验。不过，全局中心位可能沿时间几乎确定地传递，不能只由 \(C_d>0\) 推出强衰减。(251)–(253) 保留前后两端与中心的相消，允许恒定的大分量。这条推演提供从原格到带电递推的绝对误差和两侧比较，尚缺物理温度下 \(\widehat G_\chi/a^2\) 的严格指数上端。
