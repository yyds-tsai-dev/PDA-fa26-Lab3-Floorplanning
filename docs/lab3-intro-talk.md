# Lab3 課堂講解(約 10 分鐘)

投影 `spec/Lab3.pdf`,照頁面順序講。每段標示時間與要放的頁面。全程只講「題目是什麼、怎麼算分、怎麼交」,不講解法;學生問解法時回「任何方法都可以,課本的 B*-tree、sequence pair 都能做,先求合法再求 WL」。

| 段落 | 時間 | 投影 |
|---|---|---|
| 1. 題目來源與一句話定義 | 1 min | 第 1 頁 Introduction |
| 2. 三種 block、feasible 的定義 | 2 min | 第 1 頁 Problem Definition |
| 3. 線長與兩種 placement constraint | 1.5 min | 第 2 頁 |
| 4. 輸入輸出格式 | 1.5 min | 第 2–3 頁 |
| 5. 範例與 verifier | 1.5 min | 第 3 頁 toy 圖 + verifier 輸出 |
| 6. 計分 | 1.5 min | 第 4 頁 Table 1 |
| 7. 執行限制、繳交、時程 | 1 min | 第 5 頁 |

---

## 1. 題目來源與一句話定義(1 min)

大家好,Lab3 是 floorplanning。上課講過 floorplanning 是在固定的晶片外框裡決定每個 block 的形狀和位置。這次的題目改編自今年 ICCAD CAD Contest 的 Problem C,Intel 出的 FloorSet,我們把它簡化成課堂作業的規模。

一句話:給你一個固定的 W×H 外框和一堆矩形 block,把每個 block 放進外框、不能重疊、不能旋轉,線長越短越好,並且盡量滿足兩種 placement constraint。所有座標和尺寸都是整數。

跟 Lab2 不同的地方有三點:外框是給定的,不是自己算的;block 有三種,不是只有 hard block;多了 MIB 和 boundary 兩種 constraint。

## 2. 三種 block 與 feasible(2 min)

看 Problem Definition。每個 block 是一個矩形,用左下角 (x, y) 和寬高 (w, h) 描述。三種 block:

第一種 soft block,只給面積 a。寬高你自己決定,但有兩個限制:面積誤差在 1% 以內,也就是 |wh − a| 乘 100 不超過 a;長寬比在 1/3 到 3 之間。因為 w、h 要是整數,面積通常湊不到剛好,1% 的容忍就是給這個用的。

第二種 fixed-shape block,寬高給定,你只決定位置。第三種 preplaced block,寬高和位置全部給定,你照抄就好,它是障礙物。

什麼叫 feasible:每個 block 都在外框內,任兩個 block 不重疊。注意「碰到」是允許的,邊貼邊沒問題,只有面積真的交疊才算 overlap。

Whitespace ratio 是外框面積扣掉所有 block 面積的比例。公開測資大約 11%,隱藏測資會比較緊,最低大約 5%。5% 的意思是外框幾乎塞滿,隨便擺一定放不進去,這是這次作業真正的難點。

## 3. 線長與 placement constraint(1.5 min)

線長:每條 connection 連兩個端點,端點是 block 或 terminal。block 的位置取中心點 (x + w/2, y + h/2),terminal 是外框邊上的固定點。線長是權重乘曼哈頓距離的總和。中心點可能是 .5,所以線長是 0.5 的倍數。

兩種 constraint,都是「違反不會死,只是扣分」:

MIB group,一組 soft block,面積目標相同,要求它們的 (w, h) 完全一樣。位置不限。你可以想成同一個 IP 複製好幾份,形狀要一致。

Boundary constraint,要求某個 block 貼到外框的某一邊。LEFT 就是 x = 0,RIGHT 就是 x + w = W,以此類推。如果列兩個相鄰的邊,就是要佔住那個角落。

## 4. 輸入輸出格式(1.5 min)

輸入用空白分隔 token 讀就好,換行沒有意義。順序固定:OUTLINE、WLTHRESHOLD、ASPECTRATIO、BLOCKS、TERMINALS、CONNECTIONS、MIBS、BOUNDARIES,每個 count 後面接剛好那麼多筆。

WLTHRESHOLD 是 T,等一下計分會用到,它是助教的 floorplanner 在這個測資上跑出來的線長。

兩個要注意的數字:block 最多 200 個;面積和線長會超過 32-bit,請用 64-bit 整數,這是每年都有人踩的坑。

輸出三部分:第一行 WIRELENGTH 加上你算的線長,第二行 BLOCKS 加上 block 數,接下來每行一個 block:名字、x、y、w、h,五個整數 token,順序隨意。你回報的線長要跟 verifier 算的差在 0.01 以內,否則線長那 5 分是 0,所以請用跟 spec 一樣的公式自己算一次。

## 5. 範例與 verifier(1.5 min)

第 3 頁是一個六個 block 的 toy case,左邊輸入、右邊輸出,下面是圖。藍色 soft、橘色 fixed-shape、灰色斜線是 preplaced。S1 和 S2 是一個 MIB group,圖上用紫色虛線框起來,兩個都是 150×100。F1 要佔左下角,S3 要貼右邊,圖上用粗的洋紅色線標出要貼的邊。

下面是 verifier 的輸出。八項 gate check 一項一項印 PASS 或 FAIL,然後印 FEASIBLE、你報的線長、它算的線長、T,最後四個項目的分數和總分。FAIL 的時候它會印第一個違規,例如 `Overlap: S3 P1`,方便你除錯。

verifier 跟公開測資一起發,評分用的是同一個 binary。寫完程式先跑 verifier,總分它直接告訴你。

## 6. 計分(1.5 min)

五個測資,一個公開四個隱藏,每個 20 分。看 Table 1。

Gate 10 分,是門檻:格式對、每個 block 恰好出現一次、尺寸正、fixed 和 preplaced 照給定、soft 的面積和長寬比合規、在外框內、不重疊,加上 120 秒內跑完而且單執行緒。任何一項不過,這個測資整個 0 分,不是只扣 10 分。所以第一優先是合法解,再談線長。

線長 5 分:線長小於等於 T 拿滿;T 到 1.05T 之間線性遞減;超過 1.05T 是 0。T 是助教的參考解,要拿滿要做到跟參考解一樣好。

Boundary 3 分和 MIB 2 分按滿足比例給。這兩項是合法解上面的加分,先確保 feasible 再去追。

隱藏測資跟公開測資同格式、同保證,只是 block 更多、whitespace 更緊、constraint 更密。每個測資都保證有一組解可以同時滿足全部 MIB 和 boundary。不要只對公開測資調參數。

## 7. 執行限制、繳交、時程(1 min)

執行:Makefile 編出來的執行檔要叫 `Lab3`,助教執行 `./Lab3 input output`,再跑 `./verifier input output`。每個測資 120 秒 wall-clock,在課程工作站上量,工作站的 CPU 和 g++ 版本都寫在 spec 上。禁止多執行緒,抓到就是 gate 不過。最後一定要在工作站上編譯、跑過一次,在工作站編不過就是 0 分。

繳交:資料夾用學號命名,裡面放 source、Makefile、readme.txt,在 Linux 下 `tar cvf 學號.tar 學號`,上傳 e3。不用寫報告。

時程:今天釋出,截止 11/23 23:59。遲交每天扣 20%,不足一天算一天。可以用 AI 工具,但程式要自己寫自己交,會做相似度比對,高度相似的兩份都是 0 分。

有問題寄信或課後來找我。

---

## 講的時候注意

- 第 2 段「碰到不算 overlap」和第 4 段「用 64-bit」、「自己算線長要跟 verifier 一致」是歷年最多人踩的坑,講慢一點。
- 第 6 段強調「gate 不過整題 0 分」,學生常以為只扣 10 分。
- 有人問「要多好才拿滿線長分」:T 是參考解的中位數,1.05T 內有部分分數,先求合法再優化。
- 有人問「隱藏測資 whitespace 多緊」:spec 寫大約 5% 以上,不要再給更精確的數字。
- 有人問「可以用什麼演算法」:任何方法都可以,B*-tree、sequence pair、解析法都行,不限制。
- 不要提 generator、校準流程、參考解的細節。
