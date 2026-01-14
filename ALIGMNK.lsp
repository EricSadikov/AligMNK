(vl-load-com)

;;; ==========================================================================
;;; КОМАНДА: ALIGMNK
;;; Описание: Выравнивает выбранные объекты методом наименьших квадратов (Best Fit).
;;;           Требует 3 или более пар точек.
;;;           Выполняет преобразование твердого тела (Вращение + Перемещение).
;;;           НЕ масштабирует объекты.
;;; ==========================================================================

(defun c:ALIGMNK (/ *error* 
                   doc 
                   ss 
                   pt-src-list pt-dst-list 
                   pt1 pt2 
                   osmode-old osmode3d-old 
                   centroid-src centroid-dst 
                   pt-src-centered pt-dst-centered
                   mat-cov 
                   rot-mat 
                   trans-vec 
                   final-matrix
                   i en obj
                   report-mode report-str pt-results max-dist
                   p-src p-dst p-new diff dx dy dz dist dist-val luprec line idx
                   err)

  ;; --- Обработчик ошибок ---
  (defun *error* (msg)
    (if osmode-old (setvar "OSMODE" osmode-old))
    (if osmode3d-old (setvar "3DOSMODE" osmode3d-old))
    (if doc (vla-EndUndoMark doc))
    (if (and msg (not (wcmatch (strcase msg) "*BREAK*,*CANCEL*,*EXIT*")))
      (princ (strcat "\nОшибка: " msg))
    )
    (princ)
  )

  ;; --- Инициализация ---
  (setq doc (vla-get-ActiveDocument (vlax-get-acad-object)))
  (vla-StartUndoMark doc)

  ;; Сохранение и очистка переменных привязки
  (setq osmode-old (getvar "OSMODE"))
  (setq osmode3d-old (getvar "3DOSMODE"))
  
  ;; Выбор объектов
  (princ "\nВыберите объекты для выравнивания: ")
  (setq ss (ssget))
  
  (if (not ss)
    (progn
      (princ "\nОбъекты не выбраны.")
      (exit)
    )
  )

  ;; --- Цикл ввода точек ---
  (setq pt-src-list '())
  (setq pt-dst-list '())
  
  (while (setq pt1 (getpoint (strcat "\nУкажите исходную точку " (itoa (1+ (length pt-src-list))) ": ")))
    (setq pt2 (getpoint pt1 (strcat "\nУкажите целевую точку " (itoa (1+ (length pt-dst-list))) ": ")))
    (if (and pt1 pt2)
      (progn
        ;; Преобразование из ПСК в МСК немедленно
        (setq pt1 (trans pt1 1 0))
        (setq pt2 (trans pt2 1 0))
        (setq pt-src-list (cons pt1 pt-src-list))
        (setq pt-dst-list (cons pt2 pt-dst-list))
        
        ;; Рисование временной линии для визуализации связи
        (grdraw (trans pt1 0 1) (trans pt2 0 1) 1 1) 
      )
    )
  )
  
  ;; Переворот списков для сохранения порядка
  (setq pt-src-list (reverse pt-src-list))
  (setq pt-dst-list (reverse pt-dst-list))

  ;; --- Проверка валидности ---
  (if (< (length pt-src-list) 3)
    (progn
      (princ "\nОшибка: Для 3D выравнивания методом наименьших квадратов требуется минимум 3 пары точек.")
      (vla-EndUndoMark doc)
      (exit)
    )
  )

  ;; --- Фаза вычислений ---
  (princ "\nВычисление трансформации Best Fit...")

  ;; Отключение привязок для вычислений/трансформации
  (setvar "OSMODE" 0)
  (setvar "3DOSMODE" 0)

  ;; 1. Вычисление центроидов
  (setq centroid-src (lm:get-centroid pt-src-list))
  (setq centroid-dst (lm:get-centroid pt-dst-list))

  ;; 2. Центрирование точек (Нормализация)
  (setq pt-src-centered (mapcar '(lambda (p) (lm:v- p centroid-src)) pt-src-list))
  (setq pt-dst-centered (mapcar '(lambda (p) (lm:v- p centroid-dst)) pt-dst-list))

  ;; 3. Вычисление ковариационной матрицы H = Sum(Pa * Pb^T)
  (setq mat-cov (lm:covariance-matrix pt-src-centered pt-dst-centered))

  ;; 4. Вычисление матрицы поворота с использованием SVD
  (setq rot-mat (lm:compute-best-rotation mat-cov))

  ;; 5. Вычисление вектора перемещения
  (setq trans-vec (lm:v- centroid-dst (lm:mxv rot-mat centroid-src)))

  ;; 6. Построение матрицы трансформации 4x4
  (setq final-matrix (lm:make-transformation-matrix rot-mat trans-vec))

  ;; --- Фаза выполнения ---
  ;; Применение трансформации ко всем выбранным объектам
  (setq i 0)
  (while (< i (sslength ss))
    (setq en (ssname ss i))
    (setq obj (vlax-ename->vla-object en))
    
    (if (vl-catch-all-error-p (setq err (vl-catch-all-apply 'vla-TransformBy (list obj (vlax-tmatrix final-matrix)))))
       (princ (strcat "\nОшибка трансформации объекта: " (vl-catch-all-error-message err)))
    )
    (setq i (1+ i))
  )

  ;; --- Фаза отчета ---
  (setq report-mode (getvar "aligmnkreport"))
  (if (not report-mode) (setq report-mode 2)) ;; По умолчанию 2

  (if (> report-mode 0)
    (progn
      ;; Вычисление невязок
      (setq i 0)
      (setq max-dist -1.0)
      (setq report-str "Уравнивание выполнено, невязки составляют:")
      (setq pt-results '())

      ;; Цикл по точкам
      (while (< i (length pt-src-list))
         (setq p-src (nth i pt-src-list))
         (setq p-dst (nth i pt-dst-list))
         
         ;; Трансформация исходной точки: P_new = R * P + T
         (setq p-new (lm:v+ (lm:mxv rot-mat p-src) trans-vec))
         
         ;; Вычисление дельт
         (setq diff (lm:v- p-dst p-new))
         (setq dx (abs (car diff)))
         (setq dy (abs (cadr diff)))
         (setq dz (abs (caddr diff)))
         (setq dist (sqrt (+ (* dx dx) (* dy dy) (* dz dz))))
         
         ;; Сохранение результата
         (setq pt-results (cons (list (1+ i) dx dy dz dist) pt-results))
         
         ;; Отслеживание максимума
         (if (> dist max-dist) (setq max-dist dist))
         
         (setq i (1+ i))
      )
      (setq pt-results (reverse pt-results))
      
      ;; Форматирование строки
      (setq luprec (getvar "LUPREC"))
      (foreach item pt-results
         (setq idx (nth 0 item))
         (setq dx (rtos (nth 1 item) 2 luprec))
         (setq dy (rtos (nth 2 item) 2 luprec))
         (setq dz (rtos (nth 3 item) 2 luprec))
         (setq dist (rtos (nth 4 item) 2 luprec))
         (setq dist-val (nth 4 item))
         
         (setq line (strcat "\nТчк " (itoa idx) ": dX=" dx ", dY=" dy ", dZ=" dz ", Расст=" dist))
         (if (equal dist-val max-dist 1e-9)
            (setq line (strcat line " Max"))
         )
         (setq report-str (strcat report-str line))
      )
      
      ;; Вывод
      (cond
        ((= report-mode 1) (princ (strcat "\n" report-str)))
        ((= report-mode 2) (alert report-str))
      )
    )
  )

  ;; --- Очистка ---
  (setvar "OSMODE" osmode-old)
  (setvar "3DOSMODE" osmode3d-old)
  (vla-EndUndoMark doc)
  (princ "\nВыравнивание завершено.")
  (princ)
)

;;; ==========================================================================
;;; МАТЕМАТИЧЕСКАЯ БИБЛИОТЕКА
;;; ==========================================================================

;;; --- Векторные операции ---

;; Сложение векторов
(defun lm:v+ (v1 v2) (mapcar '+ v1 v2))

;; Вычитание векторов
(defun lm:v- (v1 v2) (mapcar '- v1 v2))

;; Скалярное произведение векторов
(defun lm:dot (v1 v2) (apply '+ (mapcar '* v1 v2)))

;; Векторное произведение
(defun lm:cross (v1 v2)
  (list
    (- (* (cadr v1) (caddr v2)) (* (caddr v1) (cadr v2)))
    (- (* (caddr v1) (car v2)) (* (car v1) (caddr v2)))
    (- (* (car v1) (cadr v2)) (* (cadr v1) (car v2)))
  )
)

;; Масштабирование вектора
(defun lm:v*s (v s) (mapcar '(lambda (x) (* x s)) v))

;; Матрица x Вектор
(defun lm:mxv (m v)
  (mapcar '(lambda (row) (lm:dot row v)) m)
)

;; Матрица x Матрица
(defun lm:mxm (m1 m2 / m2-t)
  (setq m2-t (lm:transpose m2))
  (mapcar '(lambda (row) (lm:mxv m2-t row)) m1)
)

;; Транспонирование матрицы
(defun lm:transpose (m)
  (apply 'mapcar (cons 'list m))
)

;; Определитель матрицы (3x3)
(defun lm:det3x3 (m / r1 r2 r3)
  (setq r1 (nth 0 m))
  (setq r2 (nth 1 m))
  (setq r3 (nth 2 m))
  (+ 
    (* (nth 0 r1) (- (* (nth 1 r2) (nth 2 r3)) (* (nth 2 r2) (nth 1 r3))))
    (* (nth 1 r1) (- (* (nth 2 r2) (nth 0 r3)) (* (nth 0 r2) (nth 2 r3))))
    (* (nth 2 r1) (- (* (nth 0 r2) (nth 1 r3)) (* (nth 1 r2) (nth 0 r3))))
  )
)

;; Получение центроида списка точек
(defun lm:get-centroid (pts / vec-sum pt-count p)
  (if (zerop (length pts))
    '(0.0 0.0 0.0)
    (progn
      (setq vec-sum '(0.0 0.0 0.0))
      (setq pt-count (length pts))
      (foreach p pts
        (setq vec-sum (lm:v+ vec-sum p))
      )
      (lm:v*s vec-sum (/ 1.0 pt-count))
    )
  )
)

;; Сложение матриц
(defun lm:m+ (m1 m2)
  (mapcar 'lm:v+ m1 m2)
)

;; Внешнее произведение векторов (v1 * v2^T)
(defun lm:outer-product (v1 v2)
  (mapcar '(lambda (x) (lm:v*s v2 x)) v1)
)

;; Вычисление ковариационной матрицы (3x3)
(defun lm:covariance-matrix (pts-src pts-dst / mat-accum s d p q cnt)
  (setq mat-accum (list '(0.0 0.0 0.0) '(0.0 0.0 0.0) '(0.0 0.0 0.0)))
  (setq s pts-src)
  (setq d pts-dst)
  (setq cnt 0)
    
  (while (and s d)
    (setq p (car s))
    (setq q (car d))
    (setq s (cdr s))
    (setq d (cdr d))
    (setq cnt (1+ cnt))
      
    (setq mat-accum (lm:m+ mat-accum (lm:outer-product p q)))
  )
  mat-accum
)

;; Вспомогательная функция для сглаживания списка
(defun flatten (l)
  (cond ((null l) nil)
        ((atom l) (list l))
        (t (append (flatten (car l)) (flatten (cdr l))))))


;;; --- Реализация SVD (Полноценный метод Якоби для 3x3) ---

(defun lm:compute-best-rotation (in-cov-mat / mat-h-trans M-orig M V res U-unscaled u-cols lens min-len min-idx u-final R v-cols v-new det i col)
  ;; 1. Вычисляем M = H^T * H (Симметричная положительно полуопределенная матрица 3x3)
  (setq mat-h-trans (lm:transpose in-cov-mat))
  (setq M-orig (lm:mxm mat-h-trans in-cov-mat))
  (setq M M-orig)

  ;; 2. Итерация Якоби для поиска V (Собственные векторы M)
  ;; Инициализируем V как единичную матрицу
  (setq V (list '(1.0 0.0 0.0) '(0.0 1.0 0.0) '(0.0 0.0 1.0)))
  
  (repeat 10 ;; 10 итераций достаточно для сходимости
    (setq V (lm:jacobi-sweep M V))
    ;; Пересчитываем M полностью: M = V^T * M_orig * V
    ;; Это гарантирует стабильность и отсутствие накопления ошибок округления
    (setq M (lm:mxm (lm:transpose V) (lm:mxm M-orig V)))
  )

  ;; 3. Вычисляем U
  ;; U = H * V
  (setq U-unscaled (lm:mxm in-cov-mat V))
  
  ;; Вычисляем сингулярные числа (Длины столбцов U-unscaled)
  ;; Столбцы U-unscaled являются строками его транспонированной матрицы
  (setq u-cols (lm:transpose U-unscaled)) 
  (setq lens (mapcar '(lambda (v) (sqrt (apply '+ (mapcar '* v v)))) u-cols))
  
  ;; Находим индекс минимального сингулярного числа
  (setq min-len (car lens))
  (setq min-idx 0)
  (if (< (nth 1 lens) min-len) (setq min-len (nth 1 lens) min-idx 1))
  (if (< (nth 2 lens) min-len) (setq min-len (nth 2 lens) min-idx 2))
  
  ;; Нормализуем столбцы U
  (setq u-cols (mapcar 'lm:normalize u-cols))
  
  ;; Реконструируем нестабильный столбец (min_idx) используя векторное произведение остальных
  ;; Это гарантирует, что U строго ортонормирована, даже если ранг матрицы неполный
  (cond
    ((= min-idx 0) 
      (setq u-cols (list (lm:cross (nth 1 u-cols) (nth 2 u-cols)) (nth 1 u-cols) (nth 2 u-cols))))
    ((= min-idx 1) 
      (setq u-cols (list (nth 0 u-cols) (lm:cross (nth 2 u-cols) (nth 0 u-cols)) (nth 2 u-cols))))
    ((= min-idx 2) 
      (setq u-cols (list (nth 0 u-cols) (nth 1 u-cols) (lm:cross (nth 0 u-cols) (nth 1 u-cols)))))
  )
  
  ;; Нормализуем снова на случай, если векторное произведение не было единичным
  (setq u-cols (mapcar 'lm:normalize u-cols))
  
  ;; Собираем U обратно
  (setq U (lm:transpose u-cols))

  ;; 4. Вычисляем R = V * U^T
  (setq R (lm:mxm V (lm:transpose U)))

  ;; 5. Проверяем определитель на наличие отражения
  (setq det (lm:det3x3 R))
  
  (if (< det 0)
    (progn
      ;; Переворачиваем столбец V, соответствующий минимальному сингулярному числу
      (setq v-cols (lm:transpose V)) ;; Получаем столбцы
      (setq v-new '())
      (setq i 0)
      (foreach col v-cols
        (if (= i min-idx)
          (setq v-new (cons (lm:v*s col -1.0) v-new))
          (setq v-new (cons col v-new))
        )
        (setq i (1+ i))
      )
      ;; Переворачиваем, так как cons строит список задом наперед
      (setq V-new (lm:transpose (reverse v-new)))
      ;; Пересчитываем R
      (setq R (lm:mxm V-new (lm:transpose U)))
    )
  )

  ;; Гарантируем, что R строго ортонормирована для предотвращения ошибки "Неоднородное масштабирование"
  (setq R (lm:orthonormalize R))
  
  R
)

(defun lm:orthonormalize (m / x y z new-x new-y new-z dot-xy dot-yz dot-zx len-x len-y len-z)
  ;; Извлекаем столбцы
  (setq x (mapcar 'car m))
  (setq y (mapcar 'cadr m))
  (setq z (mapcar 'caddr m))
  
  ;; Процесс Грама-Шмидта
  ;; 1. Нормализуем X
  (setq new-x (lm:normalize x))
  
  ;; 2. Делаем Y ортогональным к X: Y' = Y - (Y.X)*X
  (setq new-y (lm:v- y (lm:v*s new-x (lm:dot y new-x))))
  (setq new-y (lm:normalize new-y))
  
  ;; 3. Вычисляем Z как векторное произведение X и Y (гарантирует идеальную ортогональность)
  (setq new-z (lm:cross new-x new-y))
  
  ;; Собираем матрицу обратно
  (lm:transpose (list new-x new-y new-z))
)

(defun lm:normalize (v / v-len)
  (setq v-len (sqrt (apply '+ (mapcar '* v v))))
  (if (zerop v-len)
    '(0.0 0.0 0.0)
    (mapcar '(lambda (x) (/ x v-len)) v)
  )
)

;; Вспомогательная функция прохода Якоби (Один проход вращений)
;; Возвращает обновленную матрицу V
(defun lm:jacobi-sweep (A V / V-curr)
  ;; A - текущее приближение диагональной матрицы (используется для вычисления углов)
  ;; V - накапливаемая матрица поворота
  (setq V-curr V)
  
  ;; Устраняем (0,1)
  (setq V-curr (lm:jacobi-rotate A V-curr 0 1))
  
  ;; Устраняем (0,2)
  (setq V-curr (lm:jacobi-rotate A V-curr 0 2))
  
  ;; Устраняем (1,2)
  (setq V-curr (lm:jacobi-rotate A V-curr 1 2))
  
  V-curr
)

(defun lm:jacobi-rotate (A V p q / app aqq apq tau t-val c s v-new col-p col-q new-col-p new-col-q l-new i)
  ;; Вычисляем угол theta для аннигиляции A[p][q]
  (setq app (nth p (nth p A)))
  (setq aqq (nth q (nth q A)))
  (setq apq (nth q (nth p A)))
  
  (if (< (abs apq) 1e-10)
    V ;; Возвращаем V без изменений
    (progn
      (setq tau (/ (- aqq app) (* 2.0 apq)))
      (if (>= tau 0)
        (setq t-val (/ 1.0 (+ tau (sqrt (+ 1.0 (* tau tau))))))
        (setq t-val (/ -1.0 (- (sqrt (+ 1.0 (* tau tau))) tau)))
      )
      (setq c (/ 1.0 (sqrt (+ 1.0 (* t-val t-val)))))
      (setq s (* t-val c))
      
      ;; Обновляем V (Собственные векторы)
      (setq v-new (apply 'mapcar (cons 'list V))) ;; Транспонируем для работы со строками (которые являются столбцами)
      
      (setq col-p (nth p v-new))
      (setq col-q (nth q v-new))
      
      (setq new-col-p (lm:v- (lm:v*s col-p c) (lm:v*s col-q s)))
      (setq new-col-q (lm:v+ (lm:v*s col-p s) (lm:v*s col-q c)))
      
      ;; Реконструируем V
      (setq l-new '())
      (setq i 0)
      (repeat 3
        (cond
          ((= i p) (setq l-new (cons new-col-p l-new)))
          ((= i q) (setq l-new (cons new-col-q l-new)))
          (t (setq l-new (cons (nth i v-new) l-new)))
        )
        (setq i (1+ i))
      )
      (lm:transpose (reverse l-new))
    )
  )
)

;; Построение матрицы 4x4 из вращения 3x3 и вектора перемещения
(defun lm:make-transformation-matrix (rot trans)
  (list
    (list (nth 0 (nth 0 rot)) (nth 1 (nth 0 rot)) (nth 2 (nth 0 rot)) (nth 0 trans))
    (list (nth 0 (nth 1 rot)) (nth 1 (nth 1 rot)) (nth 2 (nth 1 rot)) (nth 1 trans))
    (list (nth 0 (nth 2 rot)) (nth 1 (nth 2 rot)) (nth 2 (nth 2 rot)) (nth 2 trans))
    (list 0.0 0.0 0.0 1.0)
  )
)

(princ "\nКоманда ALIGMNK загружена. Введите ALIGMNK для запуска.")
(princ)