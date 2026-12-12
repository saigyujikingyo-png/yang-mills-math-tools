# 单边和扩散的实际低窗、热轨迹及粗格记录

取 [WEIGHT (809)](WEIGHT.md) 的 \(X=B_1,A\)，记 \(Y=X/a^2\)，\(H_t^X=e^{-tY}\)，以 \(v_X^2=1/2,5/4\) 分别计量。\(H_t^X\) 是原平衡的自伴 Markov 算子，与原平移和规范群对易。单边版由独立 Poisson 时钟及逐原边的真实条件核给出。扩散版由光滑加权 Laplace 算子给出，紧流形上的最大值原理和常数解给出 Markov 性。时间按固定物理 \(T\) 或 \(T\sim C_0\log R\) 取，均在固定 \(R\) 先细化。

## 1　计数和主动迹

若某支撑相在 \(0<E<g_0\) 有谱，取 [WAVE (826)](WAVE.md) 的 \(\lambda=v_X^2g_2^2\)，其中 \(0<g_2<g_0\)。[TRACE](TRACE.md)、[ACTIVE](ACTIVE.md)、[GOOD](GOOD.md)、[FINITE](FINITE.md) 和 [MOMENTUM](MOMENTUM.md) 使用动力学的地方只需 Markov 正核、谱收缩、平移及 (691) 的正权。因此这些页的结论均可直接取 \(Y,H_t^X,\lambda\) 代入。具体有以下三项。

* 每个固定偶数 \(\ell\ge4,\lambda'>\lambda\)，四维原动量的任意盒 \(1\le b_\alpha\le c_0 R\) 中，至少 \(c_\ell\prod_\alpha b_\alpha\) 个不同动量各有 \(c_\ell R^{4\ell-4}\) 维严格正动力学低窗 \(Y\le\lambda'\ell\)，其中盒的定义、整数号与 (771) 完全相同。
* 在指定 \(d\) 个轴取零位的扇区 \(E_d\)，\(0\le d\le4\)，可只计规范不变部分。固定 \(u>0\)，则
\[
 \boxed{\quad
    \liminf_{R\to\infty}\liminf_{a\to0}
       \frac{\dim E_d\,{\bf1}_{(0,u\ell]}(Y)}{R^{4\ell-d}}=0
      \quad\Longrightarrow\quad
             \Delta_\xi\ge \frac{\sqrt u}{v_X}.
     \quad}                                                        \tag{827}
\]
  若只知在任一固定正窗的上端为 \(O(R^\gamma)\)，选 \(4\ell-d>\gamma\) 的固定偶数即可定正隙。若 \(\ell\) 随体积增长则用较弱的 (712)。此处允许的只是物理体积幂。
* 按 (717) 以 \(H^X_{T/(2\ell)}\) 定义主动迹。仍有不随 \(R,a,T,\ell\) 的共同上端，固定粗图与角次数截断仍有 (732)，截断后的秩仍至多为 (733)。若删去 \(o(R^{4\ell-4})\) 个任意输入方向后，或对每个固定有限截断，在规定的限序有共同指数上端 \(e^{-uT+o(T)}\)，同样得 \(\Delta_\xi\ge\sqrt u/v_X\)。前者可用 (729)，后者先固定足以见证 (734) 的截断再送 \(T\) 到无穷。

有限格的正扩散谱由紧椭圆性离散。单边版的固定低窗也可确认计数有限。第 3 节的覆盖核与 \(H^X_{T/2}\) 的算子范数误差随细化趋零，覆盖核紧，故对任一固定 \(\Lambda>0\)，在足够细的格，\(H^X_{T/2}\) 在 \(e^{-T\Lambda/2}\) 以上的谱投影有限秩。该论证不援用 (806) 的逆命题。

## 2　四维局部条件残量

将 (826) 按 (746) 分为近零 \(0<Y<\delta_0\) 和正区间 \(\delta_0\le Y\le\lambda\)，其中 \(0<\delta_0<\lambda\) 固定。以下先处理正区间至少有 \(b_*/2\) 权的情形。令 \(q\) 是在 \([0,\infty]\) 上连续、\(0\le q\le1\)、在 \([\delta_0,\lambda]\) 为一、支撑于 \([\delta_0/2,\lambda']\) 的函数，\(\lambda'>\lambda\)。

给定任意固定 \(\epsilon>0\)，存在固定物理盒 \({\cal B}\)，含 \(G\) 支撑和足够大的固定余量，使对所有充分大盒、充分细格有
\[
       \|R_{\rm out} q(Y)G\|_2\le\epsilon .                       \tag{828}
\]
\(R_{\rm out}\) 条件于该盒外的所有原边。将 \(G\) 再作任一固定长度内的短平移，或对这些短移作概率平均，同式成立，只需在一开始容纳这些支撑。证明先一致逼近
\(q(x)\) 为有限线性组合 \(\sum_i c_i x/(x+s_i^2)\)，\(s_i>0\)。事实上以 \(y=(1+x)^{-1}\) 改写，普通多项式逼近后在 \(y=1\) 减去该多项式的值，即只需逼近 \(1-(1+x)^{-k}\)。对 \((x+\rho)^{-1}\) 在 \(\rho=1\) 附近求 \(k-1\) 阶差商得到 \((1+x)^{-k}\) 的一致逼近，因在 \(\rho\ge1/2\) 上相关各阶导数统一有界。每个这样的逼近再减去 \(x=0\) 的值即可。于是 (816) 对所有盒外单位向量给出 (828)，先固定各 \(c_i,s_i\)，再由 \(e^{-r s_i/3}\) 选择物理余量 \(r\)，最后细化。

直接取
\[
       J=\tfrac12\big(G-R_{\rm out}G\big),\qquad
           |J|\le1,\qquad R_{\rm out}J=0 .
\]
它只读 \({\cal B}\) 和与内边共面的一圈原边，因为 \(G\) 的条件均值由真实内部 Wilson 条件律积分。没有把 \(q(Y)G\) 当成严格局域函数。由 (828)，
\[
 \begin{split}
       \langle J,q(Y)G\rangle
           &\ge\tfrac12(b_*/2-\epsilon),\\
       \|{\bf1}_{[\delta_0/2,\lambda']}(Y)J\|_2
           &\ge\tfrac12(b_*/2-\epsilon).
 \end{split}
\]
若要保留有界动量，先用 [RUN (690)](RUN.md) 的 \(\bar G\) 代替 \(G\)。此时在分支以前必须对 \(\bar G\) 本身应用 (826)。对 \(q(Y)\bar G\) 有一致的 \({\cal P}_{K'}\) 外小尾，由 (690) 选固定 \(K'\) 足够大即可。于是取 \(\epsilon\) 足够小，得到
\[
       \|{\cal P}_{K'}{\bf1}_{[\delta_0/2,\lambda']}(Y)J\|_2
                          \ge c>0 .                               \tag{829}
\]
\(J\) 满足 [MOMENTS (706)](MOMENTS.md) 的全部假设，故在此正区间分支，(712) 可取 \(\nu=1\)，能窗上界取任意 \(\lambda''\ell\)，\(\lambda''>\lambda'\)。另一近零分支直接用 \(\bar G\) 的普通四轴差和 \(\nu=4\)，阈值可取任意大于 \(\delta_0\) 的固定系数乘 \(\ell\)。这里的 \(\bar G\) 仍有相同物理窗和差阶。两分支可以随原格和盒改变。

## 3　原端点、覆盖和总熵

令 \(D=I\) 或 \(\Pi_0\)，全空间或零四动量。对扩散置 \(K_T=H^X_{T/2}\)。对原单边，可作下列只对日程条件化的紧版本。自原平衡出发，每根原边按独立速率一重抽至原时间 \(T/(2a^2)\)，条件于每根至少更新一次。记此核为 \(K_T\)。则
\[
 \begin{split}
      \Pr(\text{有原边未更新})
          &\le \varepsilon_a=4(R/a)^4 e^{-T/(2a^2)},\\
      K_T&=K_T^*,\qquad
             \|K_T-H^X_{T/2}\|_{\rm op}\le2\varepsilon_a .
 \end{split}                                                       \tag{830}
\]
确实时间反演日程保持条件律，每个固定日程保原平衡且为收缩，混合即得两式。固定日程时每根边最后一次写入的条件密度可先按固定格上的共同有限上端支付。其余写入按照日程顺序抽样，在上述最后写入处改为给定值，所有其他积分总共为一。故核相对原平衡的上端有限，且不依所用日程长度，\(K_T\) 为 Hilbert–Schmidt。这个上端随截止可能极坏，仅用于定义有限迹。扩散的固定格正热时刻同样为 Hilbert–Schmidt。对单边版，\(T>0\) 时 (830) 的误差是在每个固定 \(R\) 细化时趋零。原始未条件化跳跃链在连续状态空间会有原子部分，直接取其全空间迹或互信息可能为无穷。

按上述 \(K_T\) 从 \(X_0\sim\omega\) 得到 \(X_1\)。令 \(Z_D\) 在 \(D=I\) 时为零，在 \(D=\Pi_0\) 时为独立均匀的全细格平移。记
\[
   {\cal I}_D^X(T)=I(X_0;\tau_{Z_D}X_1),\qquad
   {\cal Z}_D^X(T)=\operatorname{Tr} D K_T^2,\qquad
              0\le{\cal I}_D^X(T)\le\log{\cal Z}_D^X(T).           \tag{831}
\]
由 (739) 同一计算和 Jensen。平移与覆盖条件对易。若某相在 \(0<E<g_0\) 有谱，取本页第 2 节的两分支。以 \(F=\bar G\) 或 \(J\) 分别取 \(\asymp R\) 个行位或 \(\asymp R^4\) 个盒位。使用 [INFORMATION (757)、(760)](INFORMATION.md) 的相同指数母函数和有限精度补报，热浴 \(H^X_{T/2}\) 在这些读数上的低频范数由 (826)、(829) 保证，替换 \(K_T\) 后损失至多 \(2\varepsilon_a\)。对所用 \(T=T(R)\) 先固定 \(R\)，此损失至多所需下端的一半。故 [INFORMATION (761)](INFORMATION.md) 给出
\[
 {\cal I}_D^X(T)
  \ \ge\ \min\{c R e^{-\delta_0T},\,c'R^4e^{-\lambda'T}\}
                          -C(1+\log R).
\]
由 \(\delta_0,\lambda'\) 可留任意固定严格余量，得
\[
 \boxed{\quad
   T\sim C_0\log R,\qquad
   \liminf_{R\to\infty}\liminf_{a\to0}
         \frac{\log(1+{\cal I}_D^X(T))}{\log R}\le\delta<1
   \quad\Longrightarrow\quad
         \Delta_\xi\ge\frac1{v_X}\sqrt{\frac{4-\delta}{C_0}} .
       \quad}                                                      \tag{832}
\]
可用 \(\log{\cal Z}_D^X\) 替代 \({\cal I}_D^X\)。若用迹并先删 \(O(R^\gamma)\) 个任意方向，同样成立，因每个方向贡献至多一，而严格矛盾时原迹至少是 \(e^{c R^{\delta+\epsilon}}\) 量级。一次热浴轨迹的覆盖与否在此只作 (830) 的处理，未把覆盖后的不同时间段另乘成新半群。

## 4　只保留原 Run 记录

此节从 \(X_0\sim\omega\) 按**原** \(H^X_{T/2}\) 取终点，单边版也无需条件化日程。两端各用一份真实 Run，含 [RECORD](RECORD.md) 的全部规范、出位和未知平移约定。对 (763) 的行记录及 (777) 的全表分别记 \({\cal R}^X,{\cal J}^X\)。均有同一无条件上端
\[
          0\le {\cal R}^X\le\log2,\qquad
                  0\le {\cal J}^X\le R^4\log2 .
\]
由 (826) 及同一有限字典，(765)–(768) 的证明不变，因此若 \(k_R/\log R\to\infty\)，有
\[
  \boxed{\quad
        r_X(T)=\liminf_{R\to\infty}\liminf_{a\to0}{\cal R}^X_{a,R}(T)
         \quad\Longrightarrow\quad
        \Delta_\xi\ge\frac1{v_X}
                    \sqrt{\limsup_{T\to\infty}\frac{-\log r_X(T)}T}\ .
      \quad}                                                       \tag{833}
\]
未隐藏平移时可只用一位。未知平移时 \(k_R\) 可取 \(\lceil(\log R)^{1+\epsilon}\rceil\) 或任意小正幂，不会产生裸格点数的熵。两套位置均依原真实输入推送，不要求推送后的状态是 Markov 链。

(832) 还可用更小的 \({\cal J}^X(T)\) 作检验。直接按 [TABLE](TABLE.md) 的证明，唯一须替代的是 (784) 的第一式。给定测试项 \(G\)，(782) 的 \(q(Y)\) 正区间部分仍有 \(b_1\) 的配对。先选 \(\epsilon<b_1/2\)，按 (828) 对 \(A_h q(Y)G_i\) 使用同样的四维物理余量。固定该余量后，先前位预测 \(W_i\) 只读盒外且模至多一。于是
\[
        |\langle W_i,A_h q(Y)G_i\rangle|\le\epsilon,\qquad
        \langle G_i-W_i,A_h q(Y)G_i\rangle\ge b_1/2 .
\]
这就恢复 (784) 的第二式。之后 (785)–(786) 无需变化。特别在 (788) 的定性单点自相关消失另有证明时，(832) 对 \({\cal J}^X\) 可取 \(\delta<4\)，(833) 中 \(r_X(T)\) 可改用 \({\cal J}^X(T)/R^4\) 的同一双重下极限。

这些检验目前是正指数的充分条件。本轮证明了所需的传播、原词低窗、上端归一及条件分支，尚无原 Wilson 记录随 \(T\) 的一致正指数上端。
