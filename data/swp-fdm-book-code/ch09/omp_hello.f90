program omp_hello

  use omp_lib
  implicit none

  write(*,'(a)') "This is an example program of OpenMP"
  !$omp parallel
  write(*,'(a,i2.2)') "Hello from thread number ", omp_get_thread_num()
  !$omp end parallel
  write(*,'(a)') "Program terminated."
  
end program omp_hello
