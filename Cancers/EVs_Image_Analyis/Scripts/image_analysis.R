
# This script was modified to use the new models after the whole method was modified - augmented images

# ========== split the images ============
# ------- functions ------
# create a variable outside of a function
make.vr <- function( x, name ){
  assign( name, x, envir = .GlobalEnv)
}
# --------------------------


# ============== User input ==============
print('======================== Define your directories ========================')
# Set the working directory - the user should define the folder of the project
working_dir= readline("Set the working directory path: ")
# Set the input directory - the user should define the folder which has the LionHeart images
input_dir= "Input_Data/NSCLC_Lionheart_Images/" #readline("Set the directory with Lionheart images: ")
# Set the output directory - the user should define the folder which will have the segmented images
output_dir= "Output" #readline("Set the directory to which the final images will be saved: ")
# =======================================

# =========== Clear the console =========
cat("\014")  
# =======================================

# ============= Define the paths ========
# the set working directory defined by the user
setwd(working_dir) 
# creat the output path if does not exist 
if (!file.exists(output_dir)){
  dir.create(file.path(working_dir,output_dir))
  output_path=paste0(working_dir,'/',output_dir,'/')
}

# create the proccesed folder
processed_dir='Processed_Data/'

if ( !file.exists(processed_dir)){
  dir.create(file.path(working_dir,processed_dir))
  processed_path=paste0(working_dir,'/',processed_dir,'/')
}

# set the path to the input directory
input_path=paste0(working_dir,'/',input_dir,'/')

# Message to the user
print('=============== The following directories have been set ============')
cat(paste("The working path has been defined as:",working_dir))
cat(paste("The input folder has been defined as:",input_dir))
cat(paste("The processed folder has been defined as:",processed_dir))
cat(paste("The output folder has been defined as:",output_dir))

# ========================================

image_slicing= function(input_path,processed_path){
  library(imager)
  
  all_images <- load.dir(input_path)
  data_files=list.files(input_path)
  
  for (i in c(1:length(data_files))) {
    print(data_files[i])
    folder_names=paste0('img_',substr(data_files[i],1,nchar(data_files[i])-4 ))
    
    slice_img_dir='sliced_images/'
    
    if (!file.exists(paste0(processed_path,slice_img_dir))){
      dir.create(file.path(paste0(processed_path,slice_img_dir)))
      slice_img_path=paste0(processed_path,slice_img_dir)
    }
    
    
    folder=paste0(slice_img_path,'/',folder_names,'/')
    dir.create(folder)
    img=all_images[[i]]
    for (j in 1:9){
      for (i in 1:9){
        vr.name <- paste0("sub", j, i)
        imsub(img, (width/9)*(i-1) < x & x <  i * (width/9),
              (height/9)*(j-1) < y & y <  j * (height/9)) %>%
          make.vr(name = vr.name) %>%
          save.image( file = paste0(folder,vr.name,".png"),quality = 1)  #%>%
        # plot(main = vr.name,
        #      axes = FALSE,
        #      xaxt="n", yaxt="n",
        #      xlab = "", ylab = "", ann = FALSE )
      }
    }
    
  }
  return(slice_img_path)
}

slicing_path=image_slicing(input_path,processed_path)



# ======== directory set up =================
directories_setting= function(input_path,slicing_path){
  library(stringr)
  # image slicing
  
  data_files=list.files(input_path)
  # Test directories
  # create the test images directory
  for (i in c(1:length(data_files))) {
    
    temp=paste0(slicing_path,'/', paste0('img_',substr(data_files[1],1,nchar(data_files[1])-4 )) )
    sliced_files=list.files(temp)
    
    for (i2 in c(1:length(sliced_files))) {
      
      
      test_dir='test_img/'
      
      if (!file.exists(paste0(processed_dir,test_dir) )){
        dir.create(file.path( paste0(processed_dir,test_dir) ))
        images_path_out1=paste0(paste0(processed_dir,test_dir,'/') )
      }
      
      
      images_path_in1=paste0(temp,'/',sliced_files[1])
      
      images_path_in3=str_replace(images_path_in1,'png','JPEG')
      image_out_id1=substr(images_path_in1,nchar(images_path_in1)-16,nchar(images_path_in1))
      image_out_id2=str_replace(image_out_id1,'/','_')
      image_out_id3=str_replace(image_out_id2,'png','JPEG')
      file.copy(images_path_in3, paste0(images_path_out1,image_out_id3) )
    }
  }
  return(images_path_out1)
  
  
}
# =====================================================


test_path=directories_setting(input_path,slicing_path)

# ============= data preprocessing ================
data_processing=function(slicing_path,test_path){
  library(EBImage)
  library(colordistance)
  library(HistogramTools)
  
  data_folders=slicing_path 
  input_data_path=test_path 
  samples_path=list.files(data_folders)
  
  for (i1 in c(1:length(samples_path))) {
    
    images_path=paste0(data_folders,samples_path[i1])
    images_dir=list.files(images_path)
    images_counts=matrix(NA,ncol = 2)
    images_counts=as.data.frame(images_counts)
    colnames(images_counts)=c('Image','Counts')
    
    folder2=paste0(input_data_path,samples_path[i1],'/')
    dir.create(folder2)
    
    for (i2 in c(1:length(images_dir))) {
      f=paste0(images_path,'/',images_dir[i2])
      img = EBImage::readImage(f)
      print(f)
      print(img)
      EBImage::display(img, method="raster",all=T)
      
      converted_img=img[,,1:3]
      converted_img1= EBImage::resize(converted_img,128,128)
      EBImage::display(converted_img1, method="raster",all=T)
      
      converted_img2=getFrame(converted_img1,2)
      
      f1 = makeBrush(3, shape='disc', step=FALSE)
      f1 = f1/sum(f1)
      converted_img3 = filter2(converted_img2, f1)
      converted_img4= clahe(converted_img3)
      
      EBImage::display(converted_img4, method="raster",all=T)
      converted_img5=array(c(getFrame(converted_img1,1),converted_img4@.Data,getFrame(converted_img1,3)),dim = c(128,128,3))
      final_converted_img=EBImage::Image(converted_img5,colormode = 'Color')
      EBImage::display(final_converted_img, method="raster",all=T)
      
      
      
      gray_img=converted_img1
      colorMode(gray_img) = Grayscale
      EBImage::display(gray_img,method = 'raster',all=T)
      new_im=getFrame(gray_img,2)
      
      
      EBImage::display(new_im,method = 'raster')
      
      f2 = makeBrush(5, shape='disc', step=FALSE)
      f2 = f2/sum(f2)
      new_im2=clahe(new_im)
      new_im2 = filter2(new_im2, f2)
      
      
      EBImage::display(new_im2,method = 'raster')
      new_im3=new_im2
      for (i in c(1:dim(new_im2@.Data)[1])) {
        for (j in c(1:dim(new_im2@.Data)[2])) {
          if(new_im3@.Data[i,j]>max(new_im2)/3 ){
            
            new_im3@.Data[i,j]=new_im@.Data[i,j]+0.1
            
          }else{
            new_im3@.Data[i,j]=new_im2@.Data[i,j]
          }
          
        }
      }
      EBImage::display(new_im3,method = 'raster')
      z=hist(new_im3,breaks=1000)
      quant=ApproxQuantile(z, .99)
      quant2=ApproxQuantile(z, .98)
      
      new_im4=new_im3
      for (i in c(1:dim(new_im3@.Data)[1])) {
        for (j in c(1:dim(new_im3@.Data)[2])) {
          if(new_im3@.Data[i,j]<quant ){
            if(new_im3@.Data[i,j]> quant-quant2 ){
              new_im4@.Data[i,j]=0
            }else{
              new_im4@.Data[i,j]=new_im3@.Data[i,j]-quant2
            }
            
            if(new_im4@.Data[i,j]<0){
              new_im4@.Data[i,j]=0
            }
            
          }else{
            new_im4@.Data[i,j]=new_im3@.Data[i,j]
          }
          
        }
      }
      
      EBImage::display(new_im4,method = 'raster')
      hist(new_im2,breaks=1000)
      abline(v=quant)
      abline(v=quant2)
      abline(v=quant-quant2)
      # create image mask
      my_img=new_im4
      disc = makeBrush(3, "box")
      disc = disc / sum(disc)
      offset = 0.02
      nuc_bg = filter2( my_img, disc )
      nuc_th = my_img > nuc_bg + offset
      nuc_th = fillHull(nuc_th)
      EBImage::display(nuc_th, method="raster", all=TRUE)
      
      writeImage(final_converted_img, paste0(folder2,substr(images_dir[i2],1,nchar(images_dir[i2])-4),'.JPEG' ),quality = 100)
      
      
    } # loop images within a sample
    
  } # loop samples directories
  
}
# =====================================================


data_processing(slicing_path,test_path)

images_num=81*length(list.files(input_path))
# ============ convert image to array ============
img2array=function(images_num,test_path){
  # Images
  test_image_arrays=array(NA,dim = c(images_num,128,128,3)) 
  processed_files=list.files(test_path)
  data_files=list.files(input_path)
  
  n=0
  for (i1 in c(1:length(processed_files))) {
    print(paste('process image:', i1))
  
    temp=paste0(test_path, paste0('img_',substr(data_files[i1],1,nchar(data_files[i1])-4 ),'/') )
    
    processed_imgs=list.files(temp)
    
    for (i2 in c(1:length(processed_imgs))) {
      n=n+1
      new_image_path1=paste0(temp,processed_imgs[i2])
      im = EBImage::readImage(new_image_path1)
      temp_im_array=im@.Data
      test_image_arrays[n,,,]=temp_im_array
    }
    
  }
  
  arrays_dir='im2array'
  if (!file.exists(paste0(processed_path,arrays_dir))){
    dir.create(file.path(paste0(processed_path,arrays_dir)))
    arrays_path=paste0(processed_path,arrays_dir)
  }
  
  saveRDS(test_image_arrays,paste0(arrays_path,'/array.rds') )
  return(arrays_path)
  
}
# ================================================

arrays_path=img2array(images_num,test_path)


# make the predictions
# dl - working
library(keras)
# ------------------- functions -------------------
dice <- custom_metric("dice", function(y_true, y_pred, smooth = 1.0) {
  y_true_f <- k_flatten(y_true)
  y_pred_f <- k_flatten(y_pred)
  intersection <- k_sum(y_true_f * y_pred_f)
  (2 * intersection + smooth) / (k_sum(y_true_f) + k_sum(y_pred_f) + smooth)
})


bce_dice_loss <- function(y_true, y_pred) {
  result <- loss_binary_crossentropy(y_true, y_pred) +
    (1 - dice(y_true, y_pred))
  return(result)
}

print('load model to make predictions')

# model set up
model_configuration_path= paste0(working_dir,'/Model/VGG_HRU_REG_config_2023-03-18_20:57.json')
model_weights_path=paste0(working_dir,'/Model/VGG_HRU_REG_weights_2023-03-18_20:57.h5')

runNN=function(model_configuration_path,model_weights_path,output_path){
  model_json_config <- readLines(model_configuration_path)
  model <- model_from_json(model_json_config)
  load_model_weights_hdf5(model,model_weights_path)
  
  model %>% compile(
    optimizer = optimizer_adam(learning_rate = 0.0001),
    loss= list(
      segmentation= bce_dice_loss,
      counts= 'log_cosh' #'mse'
    ),
    loss_weights= list(
      segmentation =0.75,
      counts = 0.25
    ),
    
    weighted_metrics = list(
      segmentation=list(dice, metric_mean_iou(num_classes=2),metric_binary_accuracy), #metric_mean_iou
      counts=list("mean_absolute_error")#,"root_mean_squared_error"
    )
  )
  # 
  image_arrays=readRDS(paste0(arrays_path,"/array.rds") )
  half_residual_all_images_predictions=predict(model,image_arrays)
  
  saveRDS(half_residual_all_images_predictions,paste0(output_path,'new_predictions.rds'))
  predictions_path=paste0(output_path,'new_predictions.rds')
  
  return(predictions_path)
}

pred_path=runNN(model_configuration_path,model_weights_path,output_path)


images_predictions=readRDS(pred_path)


# do the overlay
output_img=function(arrays_path,pred_path,input_path,output_path){
  test_image_arrays=readRDS(paste0(arrays_path,"/array.rds") )
  half_residual_all_images_predictions=readRDS(pred_path)
  data_files=list.files(input_path)
  results_path=output_path
  n1=1
  n2=81
  for (i1 in c(1:length(data_files))) {
    tiff(paste0(results_path,substr(data_files[i1],1,nchar(data_files[i1])-4),'.tiff'),units = 'in',width= 4,height= 3, res=600 )
    par(mfrow=c(9,9), mar = c(0.9,0.9,0.9,0.9))
    my_seq=seq(n1, n2, length = 81)
    for (i in my_seq) {
      img <- EBImage::Image(test_image_arrays[i,,,], colormode = 'Color')
      halfres_masks=half_residual_all_images_predictions[[1]]
      pred=halfres_masks[i,,,]
      pred2=pred>0.5
      predicted_mask <- EBImage::Image(pred2)
      segmented_2 = EBImage::paintObjects(predicted_mask, img, col='#ff00ff') # #ff00ff-purple
      plot(segmented_2)
      halfres_counts_all=half_residual_all_images_predictions[[2]]
      halfres_counts_sample=round(halfres_counts_all[my_seq])
      halfres_sum_sample=sum(halfres_counts_sample)
    }
    text(x = 55, y = 112, label = paste0('counts: ',halfres_sum_sample), adj = c(0,1), col = "#FFA242", cex = 0.3)
    dev.off()
    n1=n1+81
    n2=n2+81
  }
  
}


output_img(arrays_path,pred_path,input_path,output_path)
