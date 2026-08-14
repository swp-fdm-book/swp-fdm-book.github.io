program mpi_hello

  use mpi 
  implicit none

  integer :: ierr
  integer :: id, np

  call mpi_init(ierr)                              
    
  call mpi_comm_size(mpi_comm_world, np, ierr)  
  call mpi_comm_rank(mpi_comm_world, id,  ierr)   
    
  write(*,'(a,i2,a,i2)') "Hello from node number", id, " of", np

  call mpi_finalize(ierr) 

end program mpi_hello