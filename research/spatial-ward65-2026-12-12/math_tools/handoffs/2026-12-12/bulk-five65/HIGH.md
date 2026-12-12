# 高维迹的逐点衰减及均值的能量逼近

沿用 [REGEN (508)](REGEN.md)，改取
\[
      S=\lfloor\sqrt\beta\,\ell^{-17/4}\rfloor,\quad
      s=S,\qquad a=C_*\ell^3/\sqrt\beta,\quad
      \tau=\beta^{-12},\qquad \ell=\log(2+\beta).
\]
盒边长为 \([S/2,S]\) 内的奇数，时间缝在正中。常数可依群、表示和物理周期，以下对每个具体盒统一。\(d\) 是零外边的面差，\(\mathcal H=\ker d_0^*\)。每根活动边 \(e\) 以中点计
\[
   d_e=1+\min\{\operatorname{dist}_\infty(e,\text{缝所在超面}),
                        \operatorname{dist}_\infty(e,\text{盒外壳})\}.
\]
相邻有限格步只改变常数。每个单位厚度层至多 \(CS^3\) 条边，故
\(\sum_e d_e^{-1}\le CS^3\ell\)。本页证明可取一份只依几何的 \(\Pi\) 使
\[
 \boxed{\quad
 \begin{split}
        p=\operatorname{rank}\Pi&\le CS^2\ell,\\
   \Pr\{\text{框架或切片失败，或 }\|A\|_\infty>a/1000
               \text{，或 }\max_e d_e |R_e|>a/100\}
                                      &\le Ce^{-c\ell^2}.
 \end{split}
 \quad}                                                            \tag{512}
\]
概率在每个给定盒的原 Wilson 圆边缘计算。壁缝格内余数保持实际值，空间框架仅用中心选取。投影构造不使用实际墙取值。特别这里没有对 \(S^4\) 个面上的三次余项求总变差。

## 1　双调和提升

对任一迹 \(b\)，写 \(Y=\mathsf E b\)。由提升极小性，\(\langle dY,dX\rangle=0\) 对一切 \(X\in\mathcal H\) 且 \(\mathsf L X=0\) 成立。以 \(X=d^*d e'\) 测试未触及缝和墙的内点坐标，得到 \(\Delta^2Y=0\)，与 [MEAN (399)](../bulk-three63/MEAN.md) 的消梯度相同。由 [COVARIANCE (393)](../bulk-three63/COVARIANCE.md) 有 \(\|Y\|_4\le C\|Y\|_d\)。两者推出
\[
            \sup_e d_e|Y_e|\le C\|Y\|_d .                          \tag{513}
\]
确实令 \(M=\max_e d_e|Y_e|\)，在取到最大处记 \(d_e=h\)。\(h\) 有固定上端时直接用四次范数。否则半径 \(h/3\) 的盒内 \(|Y|\le CM/h\)。由 (401) 的双调和梯度界，在半径 \(h/5\) 的盒内 \(|\nabla Y|\le CM/h^2\)。故一个半径 \(c h\) 的小盒内同方向的边值至少 \(M/(2h)\)，四维点数给 \(\|Y\|_4\ge c'M\)。这也涵盖任意颜色组合。

## 2　距墙为 \(h\) 的内点均值式

由 [GREEN 开头与 (476)–(480)](../bulk-four64/GREEN.md) 的规拼接和 [TRACE §1](../bulk-three63/TRACE.md) 的两层外框架，取 \(C_*\) 充分大，原盒无 \(\|A\|_\infty\le a/1000\) 代表的概率至多 \(Ce^{-c\ell^2}\)。这里只用一次拼接及 \(Sa\ell=o(1)\)。对长方形原圆的推广同 [TRACE](../bulk-three63/TRACE.md) 的逐轴私有边论证。给定全部盒外原边后，以 Markov 去掉边缘概率至多 \(Ce^{-c'\ell^2}\) 的外墙，余下每个合格墙都使该失败条件概率至多 \(Ce^{-c'\ell^2}\)。在整片 \(\|A\|_\infty<a\) 的归一律 \(\mu\) 上记 \(u=E_\mu A\)。有 \(\|u\|_\infty\le a/500\)，以及 (391)–(397)、(476)–(477) 的所有统一估计。

这里还需在不是中心的距离层内使用有效方程。对 \(C_0\ell\le h\le S\)，取距墙至少 \(c_0 h\) 的内点，\(c_0>0\) 固定。在其半径 \(c_1 h\) 的小盒，\(c_1\) 充分小，有
\[
 \begin{split}
  |\nabla u|&\le C a/h,\qquad
       \Delta^2u=-D_1\{\mathcal N(u)+r\},\\
   |r|&\le C\rho_h,\quad
    \rho_h=a^4+\frac{a\ell}{\beta h},\quad
    \mathcal N(v)=Q(v,v)+M(v,v,v)+\beta^{-1}\mathfrak B v .
 \end{split}                                                       \tag{514}
\]
\(D_1=d^*d\) 在内点作用，\(Q,M,\mathfrak B\) 同 (480)。只需 \(\|\mathfrak B\|\le C\)。

为核对 (514)，所有期望都在同一个大盒的 \(\mu\) 中取。首先 (399) 的粗余项 \(Ca^3\ell\) 在距墙固定步数的所有内点一致。于当前 \(h\) 盒按 (402) 同样加权取梯度上确界，吸收 \(C h a\) 并用 \(h^2a^2\ell=o(1)\)，给第一式。对大盒核 \(K,\nabla K,G\)，两输入均在当前小盒内时，它们和全格核的差依次为 \(O(h^{-2}),O(h^{-3}),O(h^{-3})\)。这是因为 [GREEN §2](../bulk-four64/GREEN.md) 的主周期化误差仍为 \(O(S^{-j})\)，其余有限个反射像距至少 \(ch\)。近区 \(\mathscr S_3''\) 中冻结均值与更换核的费用相应成为 \(Ca\ell/h\)，由
\(\sum_{|z|\le Ch} U_2^2\le C\ell,\ \sum_{|z|\le Ch} |z|U_2 U_3\le C\ell\)
及同页的近核乘积估计给出，\(U_j(z)=(1+|z|)^{-j}\)。

在外区将落在实际均值上的差分按面基点分部。距当前点 \(x\) 为 \(r\ge ch\) 的二进壳中，差分落到任一 Green 核后总计至多 \(Ca r^4r^{-5}\)，落到截断项只在 \(r\asymp h\) 出现，付同阶。距大盒边界固定步数的各个带仅有 \(O(r^3)\) 个位置落在该壳，端项及其外墙项至多 \(Ca r^3 r^{-4}\)。求和得 \(Ca/h\)。全格尾也按 \(U_2U_3\) 付 \(Ca/h\)。这样 (478) 的最后误差是 \(O(a^2\ell^2+a\ell/h)\)。对 (479) 只需在内区以梯度 \(Ca/h\) 冻结，外区尾 \(\sum_{|z|\ge ch}U_3^2=O(h^{-2})\)，得 \(O(a^2+a/h)\)。用 (477) 的三阶余项和 (480) 末段的有限行收缩即可得 (514)。全程没有把大盒条件律替换为小盒边缘律。

在同一位置再缩小固定比例，存在 \(v\) 对 \(1\le k\le C_2\ell\) 满足
\[
    \|\nabla^k v\|_\infty\le Ca(Ck/h)^k,\qquad
    \|\nabla^j(u-v)\|_\infty\le C\ell h^{2-j}\rho_h\quad(0\le j\le2).
                                                                    \tag{515}
\]
用 [SMOOTH (484)–(485)](../bulk-four64/SMOOTH.md) 在半宽固定倍 \(h\) 的盒内作原来的收缩，其小量为 \(ha+h^2a^2+h^2/\beta=o(1)\)，\(h^2\rho_h=o(a)\)。由前差的有效边距 \(d_k\)，只需 \(C_0\) 比 \(C_2\) 足够大。对 \(j=0,1\) 的误差实际不需 \(\ell\)。差值是 \(\mathcal T=\Delta^{-2}D_1\) 作用在支撑直径 \(O(h)\)、上确界 \(O(\rho_h)\) 的源上。两次前差核按 [MEAN (400)](../bulk-three63/MEAN.md) 的二进壳法至多 \(C U_4\)，在此支撑的和至多 \(C\ell\)。故 \(j=2\) 也成立。

## 3　光滑拼接及零时间和提升

对活动缝的空间坐标，用到空间墙的距离作二进层，尺度 \(h\ge h_0=\lceil C_0\ell\rceil\)，\(h\le S\)。在距离 \(<2h_0\) 的边带另保留全部坐标。每层 \([h,2h)\) 可用边长 \(c h\) 的小胞覆盖，数目至多 \(C(S/h)^2\)。固定小 \(c>0\) 使每胞扩大三倍仍可用 (515)。取光滑分区 \(\theta_\alpha\)，使边带及各小胞合计为一，每个小胞权支撑于该胞的二倍放大，阶 \(j\le2\) 的差分至多 \(C h^{-j}\)。可在每层用网格相交小胞的光滑凸起，胞上为一，外加在距墙 \(h_0\) 内为一、\(2h_0\) 外为零的边带凸起，再除以总和。边带可由六面的一维截断组合给出。邻近重叠尺度可比，重叠度有固定上端。把这些权限制到相应的各方向的空间边基点，跨墙边直接纳入边带。

取 \(k=\lceil C_2\ell\rceil\)，可先选 \(c\) 小，再选 \(C_2\) 大，最后选 \(C_0\) 大于所需固定倍 \(C_2\)。在每个小胞的三倍放大内，(515) 给 \(v\) 的缝限制以总次 \(<k\) 的离散 Newton 多项式 \(P_\alpha\) 一致逼近到 \(\beta^{-20}\)，同 [MEAN (405)](../bulk-three63/MEAN.md) 的逐步余项。只在此小胞使用 \(v\)。其零至二阶差分误差也至多 \(4\beta^{-20}\)，因支撑外多留了固定步数。把所有 \(\theta_\alpha\) 乘该类多项式的空间及边带坐标合并为 \(\mathsf L_0\)。取其 \(*\) 正交投影 \(\Pi\)。有
\[
          \dim\mathsf L_0\le CS^2 h_0+C\sum_h (S/h)^2 k^3
                              \le C'S^2\ell .
\]
同一个空间也逼近 (448) 的二次中心 \(m_\omega\)，外缝边按中心取值。的确 \(\|m_\omega\|_d\le CS^2a\)，距墙固定步外双调和，重复 (447) 的内点差分和上述分区即可。由 (445) 最高端遂有
\[
               \|\mathsf E(I-\Pi)\mathsf Lm_\omega\|_d
                                   \le\beta^{-12}.                 \tag{516}
\]

对真实均值 \(u\)，只用逐点一致误差会损失 \(S^{1/2}\)。对每个小胞令
\(b_\alpha=\theta_\alpha(\mathsf L u-P_\alpha)\)，在该胞外延零。边带贡献用已保留的坐标准确消除。由 (515) 和分区差分，
\[
    \|\nabla^j b_\alpha\|_\infty
        \le C h^{-j}\delta_h,\quad 0\le j\le 2,\qquad
         \delta_h=\ell h^2\rho_h+h^2\beta^{-20}.
\]
取一维格序列 \(\eta\)，支撑于 \(|t|\le c' h\)，\(\eta(0)=1,\ \sum_t\eta(t)=0\)，且 \(|\eta|+h|\nabla\eta|\le C\)。可由一个光滑中央凸起减去两旁同尺度凸起的适当倍数得到。\(c'\) 固定充分小使支撑在时间内层。记 \(d_s^*\) 为空间前差的伴随。定义提升
\[
   Y_i(x,t)=\eta(t)b_{\alpha,i}(x)\quad(1\le i\le3),\qquad
   Y_4(x,t)=\left(\sum_{r\le t}\eta(r)\right)d_s^* b_\alpha(x).
                                                                    \tag{517}
\]
时间散度为 \(Y_4(x,t-1)-Y_4(x,t)\)，与空间散度抵消。零时间和使 \(Y_4\) 同样紧支撑。每个一阶差分至多 \(C\delta_h/h\)，时间分量的空间差分用到 \(b_\alpha\) 的二阶差分。支撑体积 \(O(h^4)\)，故
\(\|Y\|_d\le C h\delta_h\)。同层提升的面支撑有有界重叠。先同层平方相加，再用三角不等式合层，按最佳投影
\[
 \boxed{\quad
   \|\mathsf E(I-\Pi)\mathsf L u\|_d
   \le C\sum_h(S/h)h\delta_h
   \le C\ell(S^3a^4+S^2a\ell/\beta)+CS^3\beta^{-20}=o(a).
 \quad}                                                            \tag{518}
\]
除以 \(a\) 后前两项至多 \(C(\ell^{-11/4}+\ell^{-13/2})\)。这是保持同一几何投影并达到平方根盒长所用的能量估计。

## 4　高迹的概率上端

\(\mathsf E(I-\Pi)\mathsf L\) 是 \(\mathcal H\) 上的 \(d\) 正交投影。由 (513)，\(d_e R_e\) 每个实坐标作为 \(A\) 的泛函在 \(d\) 范数下的对偶范数至多 \(C\)。在整片 \(\mu\) 下，每个这样的泛函 \(q\) 满足
\[
                 \Pr_\mu\{|q-E_\mu q|>t\}
                                  \le 2e^{-c\beta t^2}.            \tag{519}
\]
确实以 \(e^{zq}\) 作线性倾斜，(264) 的 Hessian 下端不变，故 (392) 对倾斜律给 \(\operatorname{Var}_z q\le C/\beta\)。积分两次再取指数 Markov 即得。由 (518)、(513)，\(\max_e d_e |E_\mu R_e|=o(a)\)。对 \(O(S^4)\) 个坐标求并，得合格墙整片下的高迹例外概率 \(Ce^{-c\ell^6}\)。加回合格墙外及原填写的切片例外即 (512)。这里没有对整个原格做小角假定。
