function deleteTemporaryFile(filePath)
if isfile(filePath)
    delete(filePath)
end
end
